#!/usr/bin/env python3
"""In-memory TDD tests for the CL1576 shard-combine contract.

The tests never read real CL data, never execute ChromoPainter, and create no
files.  They pin the strict row/donor ordering, 33-shard coverage, SG totals,
six-chain FS cluster shares, and the downstream ``cl1576_nnls`` format.
"""
from __future__ import annotations

import gzip
import unittest
from pathlib import Path

import numpy as np

import cl1576_nnls as nnls
import cl1576_cp as cp
import lr1964_cp_shard as lr_sh
import cl1576_combine as cb


def _matrix(row_ids, donor_ids, values):
    data = ["Recipient\t" + "\t".join(donor_ids)]
    for recipient, row in zip(row_ids, values):
        data.append(recipient + "\t" + "\t".join(str(x) for x in row))
    return ("\n".join(data) + "\n").encode("utf-8")


def _fs_metrics_rows():
    reps = {
        "A": "A_one_s4205",
        "B": "B_one_s4205",
        "D": "D_balanced_s4203",
    }
    rows = []
    for sg in cb.SUBGENOMES:
        for chain_id, seed, start_mode in cb.FS_CHAIN_SPECS[sg]:
            rows.append(
                {
                    "sg": sg,
                    "chain_id": chain_id,
                    "seed": str(seed),
                    "start_mode": start_mode,
                    "status": "complete",
                    "timing_only": "true",
                    "representative": "true" if chain_id == reps[sg] else "false",
                    "iterations": "101",
                    "maxstate_k": "2",
                    "maxstate_labels_sha256": "a" * 64,
                    "status_sha256": "b" * 64,
                }
            )
    return rows, reps


def _make_job(index, chromosome, shard_id, recipients):
    return cp.Job(
        index=index,
        manifest_path=Path(f"/virtual/manifests/{chromosome}/{shard_id}.json"),
        manifest_sha256="a" * 64,
        chromosome=chromosome,
        shard_id=shard_id,
        recipient_ids=tuple(recipients),
        output_dir=Path(f"/virtual/outputs/{chromosome}/{shard_id}"),
        cpu=0,
        chunk_index=index,
    )


def _job_dict(job):
    return {
        "index": job.index,
        "manifest_path": str(job.manifest_path),
        "manifest_sha256": job.manifest_sha256,
        "chunk_index": job.chunk_index,
        "chromosome": job.chromosome,
        "shard_id": job.shard_id,
        "recipient_count": len(job.recipient_ids),
        "recipient_ids": list(job.recipient_ids),
        "output_dir": str(job.output_dir),
        "cpu": job.cpu,
    }


def _batch_objects(job):
    parameters = cp.default_parameters()
    dispatch = {
        "schema": cp.BATCH_SCHEMA,
        "jobs": [_job_dict(job)],
        "job_count": 1,
        "parameters": parameters.as_dict(),
        "parameters_sha256": parameters.sha256(),
        "cp_binary": {"sha256": cp.CP_BINARY_SHA256},
        "cp_binary_sha256": cp.CP_BINARY_SHA256,
        "runner_sha256": "c" * 64,
        "output_root": "/virtual/outroot",
        "dispatch_dir": "/virtual/dispatch",
    }
    dispatch_sha = "d" * 64
    summary = {
        "schema": cp.BATCH_SUMMARY_SCHEMA,
        "status": "complete",
        "failed": [],
        "dispatch_manifest": "/virtual/dispatch.json",
        "dispatch_manifest_sha256": dispatch_sha,
        "job_count": 1,
        "runner_sha256": "c" * 64,
        "output_root": "/virtual/outroot",
        "dispatch_dir": "/virtual/dispatch",
        "accepted": [0],
    }
    return summary, dispatch, dispatch_sha, parameters


def _completed_status(job, *, runner_sha256, parameters_sha256):
    return {
        "schema": cp.STATUS_SCHEMA,
        "status": "complete",
        "validated": True,
        "runtime_verified": True,
        "empar_runtime_verified": True,
        "dry_run": False,
        "chromosome": job.chromosome,
        "shard_id": job.shard_id,
        "chunk_index": job.chunk_index,
        "manifest_sha256": job.manifest_sha256,
        "output_dir": str(job.output_dir),
        "cpu": job.cpu,
        "recipient_ids": list(job.recipient_ids),
        "recipient_count": len(job.recipient_ids),
        "donor_count": cp.EXPECTED_LR_INDIVIDUALS,
        "parameters_sha256": parameters_sha256,
        "runner_sha256": runner_sha256,
        "runner": {"sha256": runner_sha256},
        "cp_binary": {"sha256": cp.CP_BINARY_SHA256},
        "exit_code": 0,
        "launch_error": None,
        "timed_out": False,
        "disk_reserve_hit": False,
        "fold_requested": True,
        "fold_used": True,
        "fold_runtime_verified": True,
        "input_unchanged_after_run": True,
        "expected": {
            "donor_populations": cp.EXPECTED_LR_INDIVIDUALS,
            "recipient_count": len(job.recipient_ids),
        },
        "output_sha256": {
            f"cp.{suffix}": "e" * 64 for suffix in lr_sh.CP_ALL_SUFFIXES
        },
        "provenance_manifest_sha256": "f" * 64,
        "log_sha256": "1" * 64,
        "error": None,
    }


class MatrixParsingTests(unittest.TestCase):
    def test_standard_tsv_round_trips_through_nnls_parser(self):
        data = _matrix(
            ("CL2", "CL1"),
            ("LR1", "LR3"),
            ((1.25, 0.0), (0.5, 2.0)),
        )
        matrix = cb.parse_chunkcounts_bytes(
            data, ("CL2", "CL1"), ("LR1", "LR3"), label="synthetic"
        )
        np.testing.assert_allclose(matrix, [[1.25, 0.0], [0.5, 2.0]])
        parsed, cfactor = nnls.parse_chunkcounts_bytes(
            data, ("CL2", "CL1"), ("LR1", "LR3"), label="nnls"
        )
        np.testing.assert_allclose(parsed, matrix)
        self.assertIsNone(cfactor)

        output = cb.format_chunkcounts_tsv(("CL2", "CL1"), ("LR1", "LR3"), matrix)
        parsed_out, _ = nnls.parse_chunkcounts_bytes(
            output, ("CL2", "CL1"), ("LR1", "LR3"), label="nnls output"
        )
        np.testing.assert_allclose(parsed_out, matrix)

    def test_rejects_wrong_order_negative_nonfinite_and_zero_row_sum(self):
        bad_order = _matrix(("CL1",), ("LR1",), ((1.0,),))
        with self.assertRaises(cb.CombineError):
            cb.parse_chunkcounts_bytes(
                bad_order, ("CL0",), ("LR1",), label="order"
            )
        bad_donor = _matrix(("CL0",), ("LR2",), ((1.0,),))
        with self.assertRaises(cb.CombineError):
            cb.parse_chunkcounts_bytes(
                bad_donor, ("CL0",), ("LR1",), label="donors"
            )
        negative = _matrix(("CL0",), ("LR1",), ((-1.0,),))
        with self.assertRaises(cb.CombineError):
            cb.parse_chunkcounts_bytes(negative, ("CL0",), ("LR1",), label="neg")
        nonfinite = _matrix(("CL0",), ("LR1",), ((float("nan"),),))
        with self.assertRaises(cb.CombineError):
            cb.parse_chunkcounts_bytes(
                nonfinite, ("CL0",), ("LR1",), label="nan"
            )
        with self.assertRaises(cb.CombineError):
            cb.format_chunkcounts_tsv(("CL0",), ("LR1",), np.zeros((1, 1)))
        with self.assertRaises(cb.CombineError):
            cb.validate_matrix_values(np.zeros((1, 1)), label="zero")


class ChunkCompositionTests(unittest.TestCase):
    def test_rows_are_reordered_by_cl_roster_and_keep_donor_order(self):
        shards = [
            cb.ChunkRows(("CL2",), np.array([[2.0, 20.0]])),
            cb.ChunkRows(("CL0", "CL1"), np.array([[0.0, 1.0], [1.5, 2.5]])),
        ]
        matrix = cb.compose_chromosome(shards, ("CL0", "CL1", "CL2"), ("LR0", "LR1"))
        np.testing.assert_allclose(matrix, [[0.0, 1.0], [1.5, 2.5], [2.0, 20.0]])
        with self.assertRaises(cb.CombineError):
            cb.compose_chromosome(
                [cb.ChunkRows(("CL0",), np.ones((1, 2)))],
                ("CL0", "CL1"),
                ("LR0", "LR1"),
            )
        with self.assertRaises(cb.CombineError):
            cb.compose_chromosome(
                [
                    cb.ChunkRows(("CL0",), np.ones((1, 2))),
                    cb.ChunkRows(("CL0",), np.ones((1, 2))),
                ],
                ("CL0",),
                ("LR0", "LR1"),
            )

    def test_33_shards_are_48_each_plus_final_40_and_cover_once(self):
        cl_ids = tuple(f"CL{i:04d}" for i in range(1576))
        refs = []
        start = 0
        for index, size in enumerate([48] * 32 + [40], 1):
            refs.append(
                cb.ShardRef(
                    chromosome="chr1A",
                    shard_id=f"chunk_{index:04d}",
                    recipient_ids=cl_ids[start : start + size],
                    chunk_index=index,
                )
            )
            start += size
        self.assertEqual(cb.validate_recipient_partition(refs, cl_ids), tuple(refs))
        bad = list(refs)
        bad[-1] = cb.ShardRef(bad[-1].chromosome, bad[-1].shard_id, bad[-1].recipient_ids[:-1], 33)
        with self.assertRaises(cb.CombineError):
            cb.validate_recipient_partition(bad, cl_ids)
        duplicate = list(refs)
        duplicate[-1] = cb.ShardRef(
            duplicate[-1].chromosome,
            duplicate[-1].shard_id,
            duplicate[-1].recipient_ids[:-1] + (cl_ids[0],),
            33,
        )
        with self.assertRaises(cb.CombineError):
            cb.validate_recipient_partition(duplicate, cl_ids)
        bad_size = list(refs)
        bad_size[0] = cb.ShardRef(
            bad_size[0].chromosome,
            bad_size[0].shard_id,
            bad_size[0].recipient_ids + (cl_ids[48],),
            1,
        )
        with self.assertRaises(cb.CombineError):
            cb.validate_recipient_partition(bad_size, cl_ids)

    def test_sg_total_is_independent_columnwise_sum_of_seven(self):
        matrices = [np.full((2, 3), float(i + 1)) for i in range(7)]
        total = cb.sum_sg_matrices(matrices)
        np.testing.assert_allclose(total, np.full((2, 3), 28.0))
        with self.assertRaises(cb.CombineError):
            cb.sum_sg_matrices(matrices[:6])


class FsShareTests(unittest.TestCase):
    def test_direct_and_balanced_shares_normalize_per_chain(self):
        row = np.array([1.0, 1.0, 2.0, 2.0, 2.0])
        labels = ("a", "a", "b", "b", "b")
        labels_out, sizes, direct, balanced = cb.cluster_profile(row, labels)
        self.assertEqual(labels_out, ("a", "b"))
        np.testing.assert_array_equal(sizes, np.array([2, 3]))
        np.testing.assert_allclose(direct, [0.25, 0.75])
        np.testing.assert_allclose(balanced, [1.0 / 3.0, 2.0 / 3.0])
        self.assertAlmostEqual(float(direct.sum()), 1.0)
        self.assertAlmostEqual(float(balanced.sum()), 1.0)

    def test_wide_parse_keeps_six_chains_and_representative_marker(self):
        data = (
            "ID\tA_one_s4201\tA_one_s4202[representative]\tA_one_s4203\t"
            "A_one_s4204\tA_one_s4205\tA_one_s4206\n"
            "LR0\t1\t2\t1\t2\t1\t2\n"
            "LR1\t2\t1\t2\t1\t2\t1\n"
        ).encode()
        chains = cb.parse_fs_wide_bytes("A", data, ("LR0", "LR1"))
        self.assertEqual(len(chains), 6)
        self.assertEqual([c.chain_id for c in chains], [
            "A_one_s4201", "A_one_s4202", "A_one_s4203",
            "A_one_s4204", "A_one_s4205", "A_one_s4206",
        ])
        self.assertEqual([c.representative for c in chains], [False, True, False, False, False, False])
        self.assertEqual(chains[0].labels, ("1", "2"))

    def test_share_table_contains_each_chain_and_notes_nonformal_definition(self):
        row_ids = ("CL0", "CL1")
        matrix = np.array([[1.0, 1.0, 2.0, 2.0, 2.0], [2.0, 2.0, 1.0, 1.0, 1.0]])
        labels = ("a", "a", "b", "b", "b")
        chains = [
            cb.ChainSpec(f"chain{i}", labels, representative=(i == 0))
            for i in range(6)
        ]
        table = cb.render_fs_share_tsv("A", row_ids, matrix, chains)
        lines = table.decode().splitlines()
        self.assertEqual(lines[0], "cl_id\tchain_id\tcluster_label\tcluster_size\tdirect_share\tbalanced_share\trepresentative_chain")
        self.assertEqual(len(lines), 1 + 2 * 6 * 2)
        self.assertEqual({line.split("\t")[1] for line in lines[1:]}, {f"chain{i}" for i in range(6)})
        for i in range(6):
            rows = [line.split("\t") for line in lines[1:] if line.split("\t")[1] == f"chain{i}" and line.split("\t")[0] == "CL0"]
            self.assertEqual([r[2] for r in rows], ["a", "b"])
            self.assertAlmostEqual(sum(float(r[4]) for r in rows), 1.0)
            self.assertAlmostEqual(sum(float(r[5]) for r in rows), 1.0)
        self.assertIn("nonformal", cb.fs_share_note().lower())
        self.assertIn("cluster size", cb.fs_share_note().lower())
        metadata = cb.fs_share_metadata("A", chains)
        self.assertFalse(metadata["formal_ancestry"])
        self.assertTrue(metadata["chains_separate"])
        self.assertEqual(metadata["chain_count"], 6)
        self.assertIn("cluster size", metadata["direct_share_note"])

    def test_compressed_tsv_is_deterministic_gzip(self):
        chains = [cb.ChainSpec("chain0", ("a", "b"), False)]
        table = cb.render_fs_share_tsv("A", ("CL0",), np.array([[1.0, 2.0]]), chains)
        gz1 = cb.compress_tsv(table)
        gz2 = cb.compress_tsv(table)
        self.assertEqual(gz1, gz2)
        self.assertEqual(gzip.decompress(gz1), table)


class FsBindingTests(unittest.TestCase):
    def test_each_sg_needs_one_representative_and_timing_only_fixed_chain(self):
        rows, reps = _fs_metrics_rows()
        by_sg, parsed_reps = cb.validate_fs_chain_metrics(rows)
        self.assertEqual(parsed_reps, reps)
        self.assertEqual(len(by_sg["A"]), 6)

        duplicate = [dict(row) for row in rows]
        next(row for row in duplicate if row["chain_id"] == "A_one_s4204")["representative"] = "true"
        with self.assertRaises(cb.CombineError):
            cb.validate_fs_chain_metrics(duplicate)

        missing = [dict(row) for row in rows]
        next(row for row in missing if row["chain_id"] == reps["A"])["representative"] = "false"
        with self.assertRaises(cb.CombineError):
            cb.validate_fs_chain_metrics(missing)

        not_timing = [dict(row) for row in rows]
        not_timing[0]["timing_only"] = "false"
        with self.assertRaises(cb.CombineError):
            cb.validate_fs_chain_metrics(not_timing)

        wrong_round = [dict(row) for row in rows]
        wrong_round[0]["iterations"] = "100"
        with self.assertRaises(cb.CombineError):
            cb.validate_fs_chain_metrics(wrong_round)

    def test_wide_marker_and_per_person_label_hash_bindings(self):
        rows, reps = _fs_metrics_rows()
        by_sg, _ = cb.validate_fs_chain_metrics(rows)
        specs = [
            cb.ChainSpec(chain_id, ("1", "2"), chain_id == reps["A"])
            for chain_id, _, _ in cb.FS_CHAIN_SPECS["A"]
        ]
        self.assertEqual(cb.validate_fs_representative_markers("A", specs, by_sg["A"]), reps["A"])
        duplicate = [
            cb.ChainSpec(spec.chain_id, spec.labels, spec.chain_id in (reps["A"], "A_one_s4204"))
            for spec in specs
        ]
        with self.assertRaises(cb.CombineError):
            cb.validate_fs_representative_markers("A", duplicate, by_sg["A"])

        wide = ("1", "2")
        long = ("1", "2")
        raw = (1, 2)
        digest = cb.fs_label_hash(wide)
        self.assertEqual(
            cb.validate_fs_label_binding("A_one_s4205", wide, long, raw, digest, 2),
            digest,
        )
        with self.assertRaises(cb.CombineError):
            cb.validate_fs_label_binding("A_one_s4205", wide, ("2", "1"), raw, digest, 2)
        with self.assertRaises(cb.CombineError):
            cb.validate_fs_label_binding("A_one_s4205", wide, long, (2, 1), digest, 2)
        with self.assertRaises(cb.CombineError):
            cb.validate_fs_label_binding("A_one_s4205", wide, long, raw, "0" * 64, 2)

    def test_long_table_matches_each_individual_and_rejects_bad_order(self):
        chain_specs = {
            "C1": ("A", 4201, "balanced"),
            "C2": ("A", 4202, "balanced"),
        }
        header = "sg\tchain_id\tseed\tstart_mode\tindividual_index\tindividual\tmaxstate_label"
        rows = [
            "A\tC1\t4201\tbalanced\t0\tLR0\t1",
            "A\tC2\t4202\tbalanced\t0\tLR0\t2",
            "A\tC1\t4201\tbalanced\t1\tLR1\t3",
            "A\tC2\t4202\tbalanced\t1\tLR1\t4",
        ]
        data = (header + "\n" + "\n".join(rows) + "\n").encode()
        parsed = cb.parse_fs_long_labels_bytes(data, ("LR0", "LR1"), chain_specs)
        self.assertEqual(parsed, {"C1": ("1", "3"), "C2": ("2", "4")})
        bad = data.replace(b"LR1\t3", b"LR0\t3")
        with self.assertRaises(cb.CombineError):
            cb.parse_fs_long_labels_bytes(bad, ("LR0", "LR1"), chain_specs)


class GlobalBatchValidationTests(unittest.TestCase):
    def test_in_memory_21x33_global_jobs_reject_duplicate_or_missing(self):
        cl_ids = tuple(f"CL{i:04d}" for i in range(1576))
        jobs = []
        for chromosome in cb.CHROMOSOMES:
            start = 0
            for index, size in enumerate([48] * 32 + [40], 1):
                jobs.append(
                    _make_job(index - 1, chromosome, f"chunk_{index:04d}", cl_ids[start : start + size])
                )
                start += size
        grouped = cb.validate_global_job_set(jobs, cl_ids)
        self.assertEqual(set(grouped), set(cb.CHROMOSOMES))
        self.assertTrue(all(len(refs) == 33 for refs in grouped.values()))
        self.assertEqual(len(jobs), 21 * 33)
        with self.assertRaises(cb.CombineError):
            cb.validate_global_job_set(jobs + [jobs[0]], cl_ids)
        with self.assertRaises(cb.CombineError):
            cb.validate_global_job_set(jobs[:-1], cl_ids)
        without_chr = [job for job in jobs if job.chromosome != "chr1A"]
        with self.assertRaises(cb.CombineError):
            cb.validate_global_job_set(without_chr, cl_ids)

    def test_invalid_batch_summary_and_shard_status_are_rejected(self):
        job = _make_job(0, "chr1A", "chunk_0001", ("CL0",))
        summary, dispatch, dispatch_sha, _ = _batch_objects(job)
        cb.validate_batch_objects(summary, dispatch, dispatch_sha)
        failed_summary = dict(summary)
        failed_summary["status"] = "failed"
        with self.assertRaises(cb.CombineError):
            cb.validate_batch_objects(failed_summary, dispatch, dispatch_sha)
        with self.assertRaises(cb.CombineError):
            cb.validate_batch_objects(summary, dispatch, "0" * 64)

        parameters = cp.default_parameters()
        batch = cb.BatchRecord(
            summary_path=Path("/virtual/summary.json"),
            summary_sha256="2" * 64,
            dispatch_path=Path("/virtual/dispatch.json"),
            dispatch_sha256=dispatch_sha,
            runner_sha256="c" * 64,
            parameters_sha256=parameters.sha256(),
            parameters=parameters.as_dict(),
            cp_binary_sha256=cp.CP_BINARY_SHA256,
            jobs=(job,),
        )
        status = _completed_status(
            job,
            runner_sha256=batch.runner_sha256,
            parameters_sha256=batch.parameters_sha256,
        )
        cb.validate_completed_status_for_job(status, job, batch)
        failed_status = dict(status)
        failed_status["status"] = "failed"
        with self.assertRaises(cb.CombineError):
            cb.validate_completed_status_for_job(failed_status, job, batch)


if __name__ == "__main__":
    unittest.main(verbosity=2)
