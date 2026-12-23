#!/usr/bin/env python3
"""Tests for the CL1576 donor-list CP layer.

The synthetic tests are in memory and never create or remove files.  Two
read-only regression tests read the preserved failed chr6D pilot output and
the real formal chr6D first-shard output; they do not read CL genotypes,
overwrite source results, or write any file.
The tests pin the interface and the strict donor-list semantics selected for
the 1964 LR donors + one CL recipient shard (at most 48 diploid recipients).
"""

from __future__ import annotations

import gzip
import hashlib
import json
import types
import unittest
from pathlib import Path
from unittest import mock

import lr1964_cp_input as cp_input
import lr1964_cp_shard as lr_sh
import cl1576_cp as cl
import cl1576_combine as combine


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


DONORS = tuple(f"LR{i:04d}" for i in range(1964))
RECIPIENTS = tuple(f"CL{i:04d}" for i in range(48))
TWO_RECIPIENTS = RECIPIENTS[:2]
POSITIONS = (100, 200, 300, 400, 500)
MATRIX_NAMES = (
    "chunkcounts",
    "chunklengths",
    "prop",
    "mutationprobs",
    "regionchunkcounts",
    "regionsquaredchunkcounts",
)
REAL_FAILURE_DIR = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "57run_wheat_lr1964/cl1576_cp_v1/_pilot_chr6D_v1/chr6D/chunk_0001"
)
REAL_LR_IDS = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "57run_wheat_lr1964/cp_input_v2/chr6D/lr.ids"
)
REAL_CL_IDS = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "57run_wheat_lr1964/cl1576_phase_v1/cp_input/chr6D/chunk_0001/cl.ids"
)
REAL_FORMAL_ROOT = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "57run_wheat_lr1964/cl1576_cp_v1/formal_693_v1"
)
REAL_FORMAL_PILOT_DIR = REAL_FORMAL_ROOT / "chr6D" / "chunk_0001"
REAL_FORMAL_DISPATCH = REAL_FORMAL_ROOT / "_dispatch" / "dispatch.json"
REAL_FORMAL_SUMMARY = REAL_FORMAL_ROOT / "_dispatch" / "summary.json"
REAL_FORMAL_MANIFEST = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "57run_wheat_lr1964/cl1576_phase_v1/cp_input/chr6D/manifest.json"
)


def cohort_text() -> str:
    lines = ["sample\ttype\tlr_rank\tcl_rank\tother_rank"]
    for i in range(1964):
        lines.append(f"LR{i:04d}\tLR\t{i + 1}\t\t")
    for i in range(1576):
        lines.append(f"CL{i:04d}\tCL\t\t{i + 1}\t")
    for i in range(2164):
        lines.append(f"OT{i:04d}\tOther\t\t\t{i + 1}")
    return "\n".join(lines) + "\n"


COHORT = cl.parse_cohort_text(cohort_text(), label="synthetic cohort")


def marker_rows(positions=POSITIONS, chrom="chr1A"):
    rows = []
    alphabet = "ACGT"
    for i, pos in enumerate(positions):
        ref = alphabet[i % len(alphabet)]
        alt = alphabet[(i + 1) % len(alphabet)]
        rows.append((chrom, str(pos), f"{chrom}:{pos}", ref, alt))
    return tuple(rows)


DONOR_POSITIONS = POSITIONS
DONOR_MARKERS = marker_rows()


def markers_bytes(rows=DONOR_MARKERS) -> bytes:
    lines = ["chrom\tpos\tid\tref\talt"]
    lines.extend("\t".join(row) for row in rows)
    return ("\n".join(lines) + "\n").encode()


def phase_bytes(recipients=TWO_RECIPIENTS, positions=POSITIONS) -> bytes:
    rows = [
        "".join("01"[((i + j) % 2)] for j in range(len(positions)))
        for i in range(2 * len(recipients))
    ]
    header = (
        f"{len(rows)}\n{len(positions)}\n"
        f"P {' '.join(str(pos) for pos in positions)}\n"
    )
    return (header + "".join(row + "\n" for row in rows)).encode()


def ids_bytes(recipients=TWO_RECIPIENTS) -> bytes:
    return (
        "".join(f"{recipient}\t{recipient}\t1\n" for recipient in recipients)
        .encode()
    )


def manifest_bytes(
    phase: bytes,
    ids: bytes,
    markers: bytes,
    *,
    recipient_count: int = 2,
    chromosome: str = "chr1A",
    shard_id: str = "chr1A__s0001",
    status: str = "prepared_not_run",
    source_cohort: str = "CL",
    source_total: int = 1576,
    files: dict | None = None,
) -> bytes:
    base = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964/cl1576_input_v1")
    payload = {
        "schema": cl.RECIPIENT_MANIFEST_SCHEMA,
        "chromosome": chromosome,
        "status": status,
        "shard_id": shard_id,
        "source_cohort": source_cohort,
        "source_total_individuals": source_total,
        "recipient_count": recipient_count,
        "files": files if files is not None else {
            "phase": {
                "path": str(base / "recipient.phase"),
                "sha256": sha(phase),
            },
            "ids": {
                "path": str(base / "recipient.ids"),
                "sha256": sha(ids),
            },
            "markers": {
                "path": str(base / "recipient.markers.tsv"),
                "sha256": sha(markers),
            },
        },
    }
    return json.dumps(payload, sort_keys=True).encode() + b"\n"


def parsed_manifest(
    phase: bytes,
    ids: bytes,
    markers: bytes,
    **kwargs,
):
    data = manifest_bytes(phase, ids, markers, **kwargs)
    import hashlib as _hashlib
    return cl.parse_recipient_manifest_bytes(
        data,
        manifest_path=Path(
            "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
            "57run_wheat_lr1964/cl1576_input_v1/synthetic.manifest.json"
        ),
        manifest_sha256=sha(data),
    )


def valid_bundle():
    phase = phase_bytes()
    ids = ids_bytes()
    markers = markers_bytes()
    manifest = parsed_manifest(phase, ids, markers)
    shard = cl.validate_recipient_documents(
        manifest,
        phase,
        ids,
        markers,
        donor_ids=DONORS,
        donor_positions=DONOR_POSITIONS,
        donor_markers=DONOR_MARKERS,
        cohort=COHORT,
    )
    return phase, ids, markers, manifest, shard


def fake_manifest_log_paths():
    base = "/data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964"
    return (
        f"{base}/cl1576_cp_v1/chr1A/shard/donors.list",
        f"{base}/cl1576_input_v1/chr1A/shard/recipient.phase",
        f"{base}/cl1576_input_v1/chr1A/shard/recipient.ids",
        f"{base}/cl1576_cp_v1/chr1A/shard/cp",
    )


def cp_argv():
    donor_list, phase, ids, prefix = fake_manifest_log_paths()
    return cl.build_cp_argv(
        "chr1A",
        Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964/cp_input_v2/chr1A"),
        Path(phase),
        Path(ids),
        Path(donor_list),
        Path(prefix),
        cl.default_parameters(),
    )


def log_text(
    argv,
    recipient_ids,
    *,
    donor_list=None,
    phase=None,
    ids=None,
    recipient_range=None,
    omit_processing: int | None = None,
    fold: bool = True,
    donor_mode: bool = True,
) -> str:
    if donor_list is None:
        index = argv.index("-f")
        donor_list = argv[index + 1]
    if phase is None:
        phase = argv[argv.index("-Rg") + 1]
    if ids is None:
        ids = argv[argv.index("-Rt") + 1]
    if recipient_range is None:
        recipient_range = len(recipient_ids)
    lines = ["Running in cp mode", *(str(token) for token in argv[1:])]
    lines.append("Assigning parameters from command line")
    if donor_mode:
        lines.extend(
            [
                f"Will use donors and recipients specified in {donor_list}...",
                f"Will use additional recipients specified in {phase}...",
                f"Will name additional recipients from file {ids}...",
            ]
        )
    lines.extend(
        [
            " N_e value = 10",
            " Global mutation value = 0.002",
            " Region size = 2",
            "Number of EM-runs = 0",
            "Number of samples = 0",
            " num donor pops = 1964",
            f" Using individuals [1 - {recipient_range}] as recipients",
        ]
    )
    if fold:
        lines.append(
            "Using exact block-fold (-fold, Ustar=4): reproduces the dense "
            "painter's chunk counts, chunk lengths, mutation probs and "
            "-ip/-im/-in/-iM EM to floating point, the regional bootstrap to "
            "chromocombine's c, and -s samples distributionally."
        )
    for number, recipient in enumerate(recipient_ids, 1):
        if omit_processing == number:
            continue
        lines.append(f"Processing Recipient number {number}, named {recipient}")
    lines.append("ChromoPainter completed successfully.")
    return "\n".join(lines) + "\n"


def matrix_text(
    donor_ids,
    recipient_ids,
    *,
    extra=None,
    zero_recipient=None,
    negative=False,
    extra_values=None,
):
    header = ["Recipient"]
    if extra is not None:
        header.append(extra)
    header.extend(donor_ids)
    lines = ["\t".join(header)]
    for recipient in recipient_ids:
        values = ["0"] * len(donor_ids)
        if recipient != zero_recipient:
            values[0] = "1"
        if negative and recipient == recipient_ids[0]:
            values[0] = "-1"
        fields = [recipient]
        if extra is not None:
            fields.append(str((extra_values or {}).get(recipient, "4")))
        fields.extend(values)
        lines.append("\t".join(fields))
    return "\n".join(lines) + "\n"


def empar_text(recipient_ids, *, ne="10", mutation="0.002"):
    return "".join(
        f"EMPAR for {recipient}\n0 0.0 0.0 {ne} {mutation}\n"
        for recipient in recipient_ids
    )


def cp_outputs(recipient_ids=TWO_RECIPIENTS):
    texts = {}
    for suffix in lr_sh.CP_TEXT_SUFFIXES:
        if suffix == "EMprobs.out":
            texts[suffix] = empar_text(recipient_ids)
        else:
            extra = "num.regions" if suffix in {
                "regionchunkcounts.out",
                "regionsquaredchunkcounts.out",
            } else None
            texts[suffix] = matrix_text(
                DONORS, recipient_ids, extra=extra
            )
    return texts


class ParamsAndCommandTests(unittest.TestCase):
    def test_default_parameters_are_the_authorised_fixed_values(self):
        params = cl.default_parameters()
        self.assertEqual(params.ne, 10.0)
        self.assertEqual(params.mutation, 0.002)
        self.assertEqual(params.region_chunks, 2.0)
        self.assertEqual(params.seed, 20261219)
        self.assertTrue(params.fold)

    def test_donor_list_has_1964_rows_in_exact_order_and_only_D(self):
        data = cl.build_donor_list_bytes(DONORS)
        self.assertEqual(data, "".join(f"{i}\tD\n" for i in DONORS).encode())
        self.assertEqual(len(data.splitlines()), 1964)
        self.assertEqual(sum(1 for line in data.splitlines() if line.startswith(b"LR")), 1964)

    def test_command_uses_donor_file_mode_not_all_vs_all(self):
        argv = cp_argv()
        self.assertEqual(argv[0], str(cp_input.CP_BIN))
        self.assertEqual(argv[1], "cp")
        self.assertNotIn("-a", argv)
        self.assertNotIn("-j", argv)
        self.assertNotIn("-u", argv)
        self.assertNotIn("-foldU", argv)
        f_index = argv.index("-f")
        self.assertEqual(argv[f_index + 1], fake_manifest_log_paths()[0])
        self.assertEqual(argv[f_index + 2:f_index + 4], ["0", "0"])
        self.assertEqual(argv[argv.index("-Rg") + 1], fake_manifest_log_paths()[1])
        self.assertEqual(argv[argv.index("-Rt") + 1], fake_manifest_log_paths()[2])
        self.assertEqual(argv[argv.index("-n") + 1], "10")
        self.assertEqual(argv[argv.index("-M") + 1], "0.002")
        self.assertEqual(argv[argv.index("-k") + 1], "2")
        self.assertEqual(argv[argv.index("-S") + 1], "20261219")
        self.assertIn("-fold", argv)
        self.assertEqual(argv[argv.index("-g") + 1], str(
            Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
                 "57run_wheat_lr1964/cp_input_v2/chr1A/lr.phase")
        ))
        self.assertEqual(argv[argv.index("-t") + 1], str(
            Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
                 "57run_wheat_lr1964/cp_input_v2/chr1A/lr.ids")
        ))
        self.assertEqual(argv[argv.index("-r") + 1], str(
            Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
                 "57run_wheat_lr1964/cp_input_v2/chr1A/lr.rec")
        ))


PREPARE_BASE = (
    Path(
        "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
        "57run_wheat_lr1964/cl1576_phase_v1/cp_input/chr1A"
    )
)


def prepare_manifest_bytes(chunk_index=1, *, chunk_size=48, n_chunks=33):
    chunks = []
    for index in range(1, n_chunks + 1):
        start = (index - 1) * chunk_size
        end = min(index * chunk_size, 1576)
        directory = PREPARE_BASE / f"chunk_{index:04d}"
        chunks.append(
            {
                "index": index,
                "directory": str(directory),
                "start": start,
                "end": end,
                "samples": end - start,
                "phase": {
                    "path": str(directory / "cl.phase"),
                    "bytes": 1,
                    "sha256": "1" * 64,
                },
                "ids": {
                    "path": str(directory / "cl.ids"),
                    "bytes": 1,
                    "sha256": "2" * 64,
                },
            }
        )
    payload = {
        "schema": cl.PREPARE_MANIFEST_SCHEMA,
        "status": "complete",
        "mode": "execute",
        "chrom": "chr1A",
        "inputs": {
            "cp_markers": {
                "path": str(cl.RUN_ROOT / "cp_input_v2" / "chr1A" / "markers.tsv"),
                "sha256": "a" * 64,
                "bytes": 1,
            },
            "cp_rec": {
                "path": str(cl.RUN_ROOT / "cp_input_v2" / "chr1A" / "lr.rec"),
                "sha256": "b" * 64,
                "bytes": 1,
            },
            "cp_phase_projection": {
                "path": str(cl.RUN_ROOT / "cp_input_v2" / "chr1A" / "lr.phase"),
                "sha256": "c" * 64,
                "bytes": 1,
            },
            "cl_ids": {
                "path": str(cl.RUN_ROOT / "cohort_v1" / "cl.ids"),
                "sha256": cl.EXPECTED_CL_IDS_SHA256,
                "samples": 1576,
            },
            "lr_ids": {
                "path": str(cl.RUN_ROOT / "cohort_v1" / "lr.ids"),
                "sha256": cl.EXPECTED_LR_IDS_SHA256,
                "samples": 1964,
            },
        },
        "projection": {"projection_marker_count": 3913},
        "chunking": {
            "chunk_size": chunk_size,
            "n_chunks": n_chunks,
            "chunks": chunks,
        },
    }
    data = json.dumps(payload, sort_keys=True).encode()
    manifest_path = PREPARE_BASE / "manifest.json"
    return data, manifest_path, sha(data)


class PrepareManifestTests(unittest.TestCase):
    def test_prepare_manifest_selects_48_and_last_40_sample_chunks(self):
        data, path, digest = prepare_manifest_bytes()
        first = cl.parse_prepare_manifest_bytes(
            data, manifest_path=path, manifest_sha256=digest, chunk_index=1
        )
        self.assertEqual(first.schema, cl.PREPARE_MANIFEST_SCHEMA)
        self.assertEqual(first.chunk_index, 1)
        self.assertEqual(first.shard_id, "chunk_0001")
        self.assertEqual(first.recipient_count, 48)
        self.assertEqual(first.source_total_individuals, 1576)
        self.assertEqual(first.phase.path.name, "cl.phase")
        self.assertEqual(first.markers.path.name, "markers.tsv")
        last = cl.parse_prepare_manifest_bytes(
            data, manifest_path=path, manifest_sha256=digest, chunk_index=33
        )
        self.assertEqual(last.recipient_count, 40)
        self.assertEqual(last.shard_id, "chunk_0033")

    def test_prepare_manifest_rejects_bad_chunk_and_bad_pins(self):
        data, path, digest = prepare_manifest_bytes()
        with self.assertRaises(cl.ClError):
            cl.parse_prepare_manifest_bytes(
                data, manifest_path=path, manifest_sha256=digest, chunk_index=0
            )
        with self.assertRaises(cl.ClError):
            cl.parse_prepare_manifest_bytes(
                data, manifest_path=path, manifest_sha256=digest, chunk_index=34
            )
        bad = json.loads(data)
        bad["inputs"]["cl_ids"]["sha256"] = "0" * 64
        with self.assertRaises(cl.ClError):
            cl.parse_prepare_manifest_bytes(
                json.dumps(bad).encode(),
                manifest_path=path,
                manifest_sha256=sha(json.dumps(bad).encode()),
                chunk_index=1,
            )
        swapped = json.loads(data)
        swapped["chunking"]["chunk_size"] = 24
        with self.assertRaises(cl.ClError):
            cl.parse_prepare_manifest_bytes(
                json.dumps(swapped).encode(),
                manifest_path=path,
                manifest_sha256=sha(json.dumps(swapped).encode()),
                chunk_index=1,
            )

    def test_prepare_chunk_order_is_checked_against_accepted_cl_roster(self):
        data, path, digest = prepare_manifest_bytes()
        manifest = cl.parse_prepare_manifest_bytes(
            data, manifest_path=path, manifest_sha256=digest, chunk_index=1
        )
        lr_ids = tuple(f"LR{i:04d}" for i in range(1964))
        cl_ids = tuple(f"CL{i:04d}" for i in range(1576))
        cohort = cl.CohortInfo(
            lr_ids=lr_ids,
            cl_ids=cl_ids,
            other_ids=(),
            counts={"LR": 1964, "CL": 1576, "Other": 0},
            total=3540,
        )
        donor = types.SimpleNamespace(
            provenance=types.SimpleNamespace(
                input_dir=cl.RUN_ROOT / "cp_input_v2" / "chr1A",
                file_sha256={
                    "markers.tsv": "a" * 64,
                    "lr.rec": "b" * 64,
                    "lr.phase": "c" * 64,
                },
                selected_markers=3913,
            ),
            donor_ids=lr_ids,
        )
        def fake_verify(path, **kwargs):
            return lr_ids if path.name == "lr.ids" else cl_ids

        with mock.patch.object(cl, "_verify_id_list_file", side_effect=fake_verify):
            expected = cl._validate_prepare_manifest_against_donor(
                manifest, donor, cohort
            )
        self.assertEqual(expected, cl_ids[:48])

    def test_prepare_accepted_file_is_bound_to_manifest_and_chunks(self):
        data, path, digest = prepare_manifest_bytes()
        manifest = cl.parse_prepare_manifest_bytes(
            data, manifest_path=path, manifest_sha256=digest, chunk_index=1
        )
        accepted = {
            "schema": cl.PREPARE_ACCEPT_SCHEMA,
            "status": "complete",
            "chrom": "chr1A",
            "manifest": {
                "path": "manifest.json",
                "sha256": digest,
                "bytes": len(data),
            },
            "n_chunks": 33,
            "projection_marker_count": 3913,
        }
        raw = json.dumps(accepted).encode()
        with mock.patch.object(cl.lr_sh, "_require_lr_file"), mock.patch.object(
            Path, "read_bytes", return_value=raw
        ):
            stored = cl._load_prepare_accepted(manifest, data)
        self.assertEqual(stored["schema"], cl.PREPARE_ACCEPT_SCHEMA)
        self.assertEqual(stored["file"]["sha256"], sha(raw))
        bad = dict(accepted)
        bad["n_chunks"] = 34
        with mock.patch.object(cl.lr_sh, "_require_lr_file"), mock.patch.object(
            Path, "read_bytes", return_value=json.dumps(bad).encode()
        ):
            with self.assertRaises(cl.ClError):
                cl._load_prepare_accepted(manifest, data)

    def test_manifest_refs_support_prepare_chunk_objects(self):
        path = str(PREPARE_BASE / "manifest.json")
        data = json.dumps(
            {"manifests": [{"manifest": path, "chunk_index": 1}, "/abs/custom.json"]}
        ).encode()
        refs = cl.parse_manifest_refs_json_bytes(data, label="batch")
        self.assertEqual(refs[0].manifest_path, PREPARE_BASE / "manifest.json")
        self.assertEqual(refs[0].chunk_index, 1)
        self.assertIsNone(refs[1].chunk_index)
        with self.assertRaises(cl.ClError):
            cl.parse_manifests_json_bytes(data, label="batch")
        with self.assertRaises(cl.ClError):
            cl.parse_manifest_refs_json_bytes(
                json.dumps(
                    [
                        {"manifest": path, "chunk_index": 1},
                        {"manifest": path, "chunk_index": 1},
                    ]
                ).encode(),
                label="batch",
            )


class ManifestAndRecipientTests(unittest.TestCase):
    def test_valid_synthetic_recipient_bundle(self):
        phase, ids, markers, manifest, shard = valid_bundle()
        self.assertEqual(shard.recipient_ids, TWO_RECIPIENTS)
        self.assertEqual(shard.chromosome, "chr1A")
        self.assertEqual(shard.shard_id, "chr1A__s0001")
        self.assertEqual(shard.positions, POSITIONS)
        self.assertEqual(shard.recipient_count, 2)
        self.assertEqual(shard.manifest_sha256, manifest.manifest_sha256)
        self.assertEqual(shard.phase_sha256, sha(phase))
        self.assertEqual(shard.ids_sha256, sha(ids))
        self.assertEqual(shard.markers_sha256, sha(markers))

    def test_manifest_rejects_wrong_records(self):
        phase, ids, markers, manifest, _ = valid_bundle()
        bad = json.loads(manifest_bytes(phase, ids, markers))
        bad["source_cohort"] = "LR"
        with self.assertRaises(cl.ClError):
            cl.parse_recipient_manifest_bytes(
                json.dumps(bad).encode(),
                manifest_path=Path("/tmp/x.json"),
                manifest_sha256=sha(json.dumps(bad).encode()),
            )
        bad = json.loads(manifest_bytes(phase, ids, markers))
        bad["recipient_count"] = 49
        with self.assertRaises(cl.ClError):
            cl.parse_recipient_manifest_bytes(
                json.dumps(bad).encode(),
                manifest_path=Path("/tmp/x.json"),
                manifest_sha256=sha(json.dumps(bad).encode()),
            )
        bad = json.loads(manifest_bytes(phase, ids, markers))
        bad["status"] = "failed"
        with self.assertRaises(cl.ClError):
            cl.parse_recipient_manifest_bytes(
                json.dumps(bad).encode(),
                manifest_path=Path("/tmp/x.json"),
                manifest_sha256=sha(json.dumps(bad).encode()),
            )

    def test_manifest_file_sha_must_match_actual_bytes(self):
        phase, ids, markers, _, _ = valid_bundle()
        manifest_data = manifest_bytes(phase, ids, markers)
        manifest = cl.parse_recipient_manifest_bytes(
            manifest_data,
            manifest_path=Path("/tmp/x.json"),
            manifest_sha256=sha(manifest_data),
        )
        with self.assertRaises(cl.ClError):
            cl.validate_recipient_documents(
                manifest,
                phase + b"0\n",
                ids,
                markers,
                donor_ids=DONORS,
                donor_positions=DONOR_POSITIONS,
                donor_markers=DONOR_MARKERS,
                cohort=COHORT,
            )

    def test_phase_sites_must_match_donor_positions(self):
        phase = phase_bytes(positions=(100, 201, 300, 400, 500))
        # Marker file and phase must be internally consistent; use the same
        # altered positions.  Donor positions remain the reference.
        markers = markers_bytes(marker_rows((100, 201, 300, 400, 500)))
        ids = ids_bytes()
        manifest = parsed_manifest(phase, ids, markers)
        with self.assertRaises(cl.ClError):
            cl.validate_recipient_documents(
                manifest,
                phase,
                ids,
                markers,
                donor_ids=DONORS,
                donor_positions=DONOR_POSITIONS,
                donor_markers=DONOR_MARKERS,
                cohort=COHORT,
            )

    def test_alleles_must_match_donor_marker_rows(self):
        phase = phase_bytes()
        ids = ids_bytes()
        altered = list(DONOR_MARKERS)
        chrom, pos, mid, ref, alt = altered[1]
        altered[1] = (chrom, pos, mid, ref, "G" if alt != "G" else "A")
        markers = markers_bytes(tuple(altered))
        manifest = parsed_manifest(phase, ids, markers)
        with self.assertRaises(cl.ClError):
            cl.validate_recipient_documents(
                manifest,
                phase,
                ids,
                markers,
                donor_ids=DONORS,
                donor_positions=DONOR_POSITIONS,
                donor_markers=DONOR_MARKERS,
                cohort=COHORT,
            )

    def test_phase_alleles_must_be_binary_and_rows_full_length(self):
        original = phase_bytes()
        p_line_end = original.index(b"\nP ") + 2
        row_start = original.index(b"\n", p_line_end) + 1
        phase = bytearray(original)
        # Replace one allele with an invalid symbol while keeping similar size.
        phase[row_start] = ord("2")
        phase = bytes(phase)
        ids = ids_bytes()
        markers = markers_bytes()
        manifest = parsed_manifest(phase, ids, markers)
        with self.assertRaises(cl.ClError):
            cl.validate_recipient_documents(
                manifest,
                phase,
                ids,
                markers,
                donor_ids=DONORS,
                donor_positions=DONOR_POSITIONS,
                donor_markers=DONOR_MARKERS,
                cohort=COHORT,
            )

    def test_ids_must_be_unique_included_and_cl(self):
        phase = phase_bytes()
        markers = markers_bytes()
        for bad_ids in (
            ids_bytes(TWO_RECIPIENTS).replace(b"CL0001\tCL0001\t1", b"CL0001\tCL0001\t0"),
            ids_bytes((TWO_RECIPIENTS[0], TWO_RECIPIENTS[0])),
            ids_bytes((TWO_RECIPIENTS[0], "LR0000")),
        ):
            manifest = parsed_manifest(phase, bad_ids, markers)
            with self.assertRaises(cl.ClError):
                cl.validate_recipient_documents(
                    manifest,
                    phase,
                    bad_ids,
                    markers,
                    donor_ids=DONORS,
                    donor_positions=DONOR_POSITIONS,
                    donor_markers=DONOR_MARKERS,
                    cohort=COHORT,
                )

    def test_manifest_sha_argument_is_checked(self):
        data = manifest_bytes(phase_bytes(), ids_bytes(), markers_bytes())
        with self.assertRaises(cl.ClError):
            cl.parse_recipient_manifest_bytes(
                data,
                manifest_path=Path("/tmp/x.json"),
                manifest_sha256="0" * 64,
            )


class LogAndOutputTests(unittest.TestCase):
    def test_valid_donor_mode_log_and_all_48_recipients(self):
        argv = cp_argv()
        text = log_text(argv, RECIPIENTS)
        result = cl.validate_cp_log(
            text,
            cp_argv=argv,
            parameters=cl.default_parameters(),
            recipient_ids=RECIPIENTS,
        )
        self.assertEqual(result["recipient_numbers"], [1, 48])
        self.assertEqual(result["processing_recipient_rows"], 48)
        self.assertTrue(result["fold_runtime_verified"])
        self.assertEqual(result["num_donor_pops"], 1964)

    def test_log_rejects_first_recipient_only_bug(self):
        argv = cp_argv()
        with self.assertRaises(cl.ClError):
            cl.validate_cp_log(
                log_text(argv, RECIPIENTS, recipient_range=1),
                cp_argv=argv,
                parameters=cl.default_parameters(),
                recipient_ids=RECIPIENTS,
            )

    def test_log_rejects_missing_recipient_fold_or_donor_mode_evidence(self):
        argv = cp_argv()
        base = log_text(argv, RECIPIENTS)
        cases = [
            log_text(argv, RECIPIENTS, omit_processing=7),
            log_text(argv, RECIPIENTS, fold=False),
            log_text(argv, RECIPIENTS, donor_mode=False),
            base.replace("ChromoPainter completed successfully.", "ChromoPainter stopped."),
            base + "Assuming all inds are haploid....\n",
            base + "Will condition each individual on every other individual...\n",
        ]
        for text in cases:
            with self.assertRaises(cl.ClError):
                cl.validate_cp_log(
                    text,
                    cp_argv=argv,
                    parameters=cl.default_parameters(),
                    recipient_ids=RECIPIENTS,
                )

    def test_matrix_requires_exact_order_nonnegative_and_positive_rows(self):
        small_donors = ("D1", "D2", "D3")
        small_recipients = ("R1", "R2")
        good = matrix_text(small_donors, small_recipients)
        cl.validate_count_matrix(
            good,
            small_donors,
            small_recipients,
            label="chunkcounts",
        )
        for bad in (
            matrix_text(small_donors, small_recipients, zero_recipient="R2"),
            matrix_text(small_donors, small_recipients, negative=True),
        ):
            with self.assertRaises(cl.ClError):
                cl.validate_count_matrix(
                    bad, small_donors, small_recipients, label="chunkcounts"
                )
        # A recipient that is also a donor is not a valid CL donor-file case.
        with self.assertRaises(cl.ClError):
            cl.validate_count_matrix(
                matrix_text(("D1", "D2", "D3"), ("D3", "R2")),
                ("D1", "D2", "D3"),
                ("D3", "R2"),
                label="chunkcounts",
            )
        wrong_order = "Recipient\tD2\tD1\tD3\nR1\t0\t1\t0\nR2\t1\t0\t0\n"
        with self.assertRaises(cl.ClError):
            cl.validate_count_matrix(
                wrong_order, small_donors, small_recipients, label="chunkcounts"
            )

    def test_full_output_bundle_validates_1964_donors_and_cl_recipients(self):
        texts = cp_outputs()
        checks = cl.validate_cp_outputs(
            texts,
            donor_ids=DONORS,
            recipient_ids=TWO_RECIPIENTS,
            parameters=cl.default_parameters(),
            samples_gzip_header="EM_iter = 0\nnsamples = 0\n",
        )
        self.assertEqual(checks["expected_donor_columns"], 1964)
        self.assertEqual(checks["expected_recipient_rows"], 2)
        self.assertTrue(checks["donor_order_equals_lr_ids"])
        self.assertTrue(checks["nonnegative_all_counts"])
        self.assertTrue(checks["positive_row_sums_all_matrices"])

    def test_full_output_bundle_rejects_bad_matrix_or_samples(self):
        texts = cp_outputs()
        texts["chunkcounts.out"] = matrix_text(
            DONORS, TWO_RECIPIENTS, zero_recipient="CL0001"
        )
        with self.assertRaises(cl.ClError):
            cl.validate_cp_outputs(
                texts,
                donor_ids=DONORS,
                recipient_ids=TWO_RECIPIENTS,
                parameters=cl.default_parameters(),
            )
        texts = cp_outputs()
        with self.assertRaises(cl.ClError):
            cl.validate_cp_outputs(
                texts,
                donor_ids=DONORS,
                recipient_ids=TWO_RECIPIENTS,
                parameters=cl.default_parameters(),
                samples_gzip_header="EM_iter = 1\nnsamples = 0\n",
            )

    def test_region_zero_rows_require_matching_counts_and_all_zero(self):
        zero_region = matrix_text(
            DONORS,
            TWO_RECIPIENTS,
            extra="num.regions",
            zero_recipient="CL0001",
            extra_values={"CL0001": "0"},
        )
        texts = cp_outputs()
        texts["regionchunkcounts.out"] = zero_region
        texts["regionsquaredchunkcounts.out"] = zero_region
        checks = cl.validate_cp_outputs(
            texts,
            donor_ids=DONORS,
            recipient_ids=TWO_RECIPIENTS,
            parameters=cl.default_parameters(),
        )
        for name in ("regionchunkcounts", "regionsquaredchunkcounts"):
            matrix = checks["matrices"][name]
            self.assertEqual(matrix["rows"], 2)
            self.assertEqual(matrix["positive_row_sums"], 1)
            self.assertEqual(matrix["zero_row_numbers"], [2])
            self.assertEqual(matrix["allowed_zero_row_numbers"], [2])
            self.assertTrue(matrix["has_allowed_zero_rows"])
            self.assertEqual(matrix["zero_row_policy"], "region_num_regions")
            self.assertEqual(matrix["extra_values"], [4.0, 0.0])
        self.assertTrue(checks["region_num_regions_counts_match"])
        self.assertEqual(
            checks["allowed_zero_row_numbers_by_matrix"]["regionchunkcounts"], [2]
        )
        self.assertEqual(
            checks["allowed_zero_row_numbers_by_matrix"]["regionsquaredchunkcounts"],
            [2],
        )
        self.assertTrue(checks["positive_row_sums_all_matrices"])
        self.assertFalse(checks["positive_row_sums_strict_all_rows"])

    def test_region_zero_rows_reject_count_or_zero_anomalies(self):
        zero_region = matrix_text(
            DONORS,
            TWO_RECIPIENTS,
            extra="num.regions",
            zero_recipient="CL0001",
            extra_values={"CL0001": "0"},
        )
        positive_region = matrix_text(
            DONORS, TWO_RECIPIENTS, extra="num.regions"
        )

        def validate_region_values(region, squared):
            texts = cp_outputs()
            texts["regionchunkcounts.out"] = region
            texts["regionsquaredchunkcounts.out"] = squared
            return cl.validate_cp_outputs(
                texts,
                donor_ids=DONORS,
                recipient_ids=TWO_RECIPIENTS,
                parameters=cl.default_parameters(),
            )

        cases = {
            "both positive counts differ": (
                positive_region,
                matrix_text(
                    DONORS,
                    TWO_RECIPIENTS,
                    extra="num.regions",
                    extra_values={"CL0001": "6"},
                ),
            ),
            "zero count but positive donor values": (
                matrix_text(
                    DONORS,
                    TWO_RECIPIENTS,
                    extra="num.regions",
                    extra_values={"CL0001": "0"},
                ),
                zero_region,
            ),
            "positive count but zero row": (
                matrix_text(
                    DONORS,
                    TWO_RECIPIENTS,
                    extra="num.regions",
                    zero_recipient="CL0001",
                ),
                positive_region,
            ),
            "zero region but positive squared count": (
                zero_region,
                positive_region,
            ),
        }
        for label, (region, squared) in cases.items():
            with self.subTest(label=label):
                with self.assertRaises(cl.ClError):
                    validate_region_values(region, squared)

        texts = cp_outputs()
        texts["chunklengths.out"] = matrix_text(
            DONORS, TWO_RECIPIENTS, zero_recipient="CL0001"
        )
        with self.assertRaises(cl.ClError):
            cl.validate_cp_outputs(
                texts,
                donor_ids=DONORS,
                recipient_ids=TWO_RECIPIENTS,
                parameters=cl.default_parameters(),
            )

    def test_mutationprobs_zero_allowed_and_marked(self):
        texts = cp_outputs()
        texts["mutationprobs.out"] = matrix_text(
            DONORS, TWO_RECIPIENTS, zero_recipient="CL0001"
        )
        checks = cl.validate_cp_outputs(
            texts,
            donor_ids=DONORS,
            recipient_ids=TWO_RECIPIENTS,
            parameters=cl.default_parameters(),
        )
        matrix = checks["matrices"]["mutationprobs"]
        self.assertEqual(matrix["positive_row_sums"], 1)
        self.assertEqual(matrix["zero_row_numbers"], [2])
        self.assertEqual(matrix["allowed_zero_row_numbers"], [2])
        self.assertTrue(matrix["has_allowed_zero_rows"])
        self.assertEqual(matrix["zero_row_policy"], "allow_all_zero")
        self.assertEqual(
            checks["allowed_zero_row_numbers_by_matrix"]["mutationprobs"], [2]
        )
        self.assertTrue(checks["positive_row_sums_all_matrices"])
        self.assertFalse(checks["positive_row_sums_strict_all_rows"])

        bad = cp_outputs()
        bad["mutationprobs.out"] = matrix_text(
            DONORS, TWO_RECIPIENTS, negative=True
        )
        with self.assertRaises(cl.ClError):
            cl.validate_cp_outputs(
                bad,
                donor_ids=DONORS,
                recipient_ids=TWO_RECIPIENTS,
                parameters=cl.default_parameters(),
            )

    def test_matrix_zero_policy_defaults_follow_matrix_name(self):
        zero_region = matrix_text(
            DONORS,
            TWO_RECIPIENTS,
            extra="num.regions",
            zero_recipient="CL0001",
            extra_values={"CL0001": "0"},
        )
        matrix = cl.validate_count_matrix(
            zero_region,
            DONORS,
            TWO_RECIPIENTS,
            label="regionchunkcounts",
            extra_column="num.regions",
        )
        self.assertEqual(matrix["allowed_zero_row_numbers"], [2])
        matrix = cl.validate_count_matrix(
            matrix_text(DONORS, TWO_RECIPIENTS, zero_recipient="CL0001"),
            DONORS,
            TWO_RECIPIENTS,
            label="mutationprobs",
        )
        self.assertEqual(matrix["allowed_zero_row_numbers"], [2])
        with self.assertRaises(cl.ClError):
            cl.validate_count_matrix(
                matrix_text(DONORS, TWO_RECIPIENTS, zero_recipient="CL0001"),
                DONORS,
                TWO_RECIPIENTS,
                label="chunkcounts",
            )


class RealFailureRegressionTests(unittest.TestCase):
    def setUp(self):
        if not REAL_FAILURE_DIR.is_dir():
            self.skipTest("preserved failed chr6D pilot output is absent")

    def test_real_failed_chr6D_chunk1_passes_all_acceptance_checks(self):
        failure = REAL_FAILURE_DIR
        status = json.loads((failure / "status.json").read_text(encoding="utf-8"))
        donor_ids = lr_sh.validate_ids_text(REAL_LR_IDS.read_text(encoding="utf-8"))
        recipient_ids = tuple(
            line.split("\t", 1)[0]
            for line in REAL_CL_IDS.read_text(encoding="utf-8").splitlines()
            if line
        )
        self.assertEqual(len(donor_ids), 1964)
        self.assertEqual(len(recipient_ids), 48)
        self.assertEqual(recipient_ids, tuple(status["recipient_ids"]))
        self.assertFalse(set(donor_ids) & set(recipient_ids))
        self.assertEqual(
            (failure / "donors.list").read_bytes(),
            "".join(f"{donor}\tD\n" for donor in donor_ids).encode("utf-8"),
        )

        # The preserved source result is the old failed record; it must not be
        # overwritten by this read-only revalidation.
        self.assertEqual(status["status"], "failed")
        self.assertFalse(status["validated"])
        self.assertEqual(
            status["error"],
            "regionchunkcounts row 29 has no positive row sum",
        )
        self.assertNotIn("checks", status)

        texts = {
            suffix: (failure / f"cp.{suffix}").read_text(encoding="utf-8")
            for suffix in lr_sh.CP_TEXT_SUFFIXES
        }
        with gzip.open(failure / "cp.samples.out.gz", "rt", encoding="utf-8") as handle:
            samples_header = handle.readline()
        checks = cl.validate_cp_outputs(
            texts,
            donor_ids=donor_ids,
            recipient_ids=recipient_ids,
            parameters=cl.default_parameters(),
            samples_gzip_header=samples_header,
        )

        self.assertEqual(checks["expected_donor_columns"], 1964)
        self.assertEqual(checks["expected_recipient_rows"], 48)
        self.assertTrue(checks["nonnegative_all_counts"])
        self.assertTrue(checks["positive_row_sums_all_matrices"])
        self.assertFalse(checks["positive_row_sums_strict_all_rows"])
        self.assertTrue(checks["donor_order_equals_lr_ids"])
        self.assertTrue(checks["recipient_order_validated"])
        self.assertTrue(checks["self_exclusion_not_applicable"])
        self.assertFalse(checks["recipient_donor_overlap"])
        expected_zeros = [29, 34, 35, 36, 43]
        for name in MATRIX_NAMES:
            matrix = checks["matrices"][name]
            self.assertEqual(matrix["rows"], 48)
            self.assertEqual(matrix["donor_columns"], 1964)
            self.assertTrue(matrix["nonnegative"])
        for name in ("regionchunkcounts", "regionsquaredchunkcounts"):
            matrix = checks["matrices"][name]
            self.assertEqual(matrix["zero_row_numbers"], expected_zeros)
            self.assertEqual(matrix["allowed_zero_row_numbers"], expected_zeros)
            self.assertTrue(matrix["has_allowed_zero_rows"])
            self.assertEqual(matrix["zero_row_policy"], "region_num_regions")
        self.assertFalse(checks["matrices"]["mutationprobs"]["has_allowed_zero_rows"])
        self.assertEqual(
            checks["allowed_zero_row_numbers_by_matrix"]["regionchunkcounts"],
            expected_zeros,
        )
        self.assertEqual(
            checks["allowed_zero_row_numbers_by_matrix"]["regionsquaredchunkcounts"],
            expected_zeros,
        )
        self.assertEqual(
            checks["allowed_zero_row_numbers_by_matrix"]["mutationprobs"], []
        )
        self.assertTrue(checks["region_num_regions_counts_match"])

        empar = checks["empar"]
        self.assertEqual(empar["empar_headers"], 48)
        self.assertEqual(empar["empar_rows_per_recipient"], 1)
        self.assertEqual(len(empar["log_likelihood_records"]), 48)

        log_bytes = (failure / "cp.stdout").read_bytes()
        log_text = log_bytes.decode("utf-8")
        log_checks = cl.validate_cp_log(
            log_text,
            cp_argv=status["cp_argv"],
            parameters=cl.default_parameters(),
            recipient_ids=recipient_ids,
        )
        self.assertTrue(log_checks["fold_runtime_verified"])
        self.assertTrue(log_checks["fold_line_present"])
        self.assertEqual(log_checks["processing_recipient_rows"], 48)
        self.assertEqual(log_checks["recipient_numbers"], [1, 48])
        self.assertEqual(log_checks["num_donor_pops"], 1964)

        time_stats = lr_sh._parse_time_v(log_text)
        self.assertEqual(status["time_stats"], time_stats)
        self.assertEqual(status["exit_code"], 0)
        self.assertFalse(status["timed_out"])
        self.assertFalse(status["disk_reserve_hit"])
        self.assertIsNone(status["launch_error"])
        self.assertGreater(status["wallclock_seconds"], 0)
        self.assertGreater(status["max_rss_bytes"], 0)
        self.assertEqual(status["max_rss_bytes"], time_stats["max_rss_bytes"])
        self.assertEqual(status["time_stats"]["time_exit_status"], 0)
        self.assertEqual(status["resources"]["max_address_space_bytes"], 8 * 1024**3)
        self.assertEqual(status["resources"]["min_free_bytes"], 100 * 1024**3)
        self.assertEqual(status["cpu"], 11)
        command = status["command"]
        self.assertEqual(command[0], "/usr/bin/time")
        self.assertIn("-v", command)
        self.assertIn("/usr/bin/taskset", command)
        self.assertEqual(command[command.index("-c") + 1], "11")

        for name, digest in status["output_sha256"].items():
            self.assertEqual(sha((failure / name).read_bytes()), digest)
        self.assertEqual(sha(log_bytes), status["log_sha256"])
        self.assertEqual(
            sha((failure / "provenance.json").read_bytes()),
            status["provenance_manifest_sha256"],
        )
        checksums = lr_sh.parse_sha256sums(
            (failure / "SHA256SUMS").read_text(encoding="utf-8")
        )
        self.assertIn("cp.stdout", checksums)
        self.assertIn("status.json", checksums)
        for name, digest in checksums.items():
            self.assertEqual(sha((failure / name).read_bytes()), digest)


def job_fixture(
    index: int = 0,
    chrom: str = "chr1A",
    shard_id: str = "s1",
    recipients=TWO_RECIPIENTS,
    cpu: int = 0,
    chunk_index=None,
    manifest_path=None,
):
    base = Path(
        "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
        "57run_wheat_lr1964/cl1576_cp_v1"
    )
    if manifest_path is None:
        manifest_path = Path(f"/abs/input/{chrom}/{shard_id}.manifest.json")
    return cl.Job(
        index=index,
        manifest_path=Path(manifest_path),
        manifest_sha256=sha(f"manifest-{chrom}-{shard_id}".encode()),
        chromosome=chrom,
        shard_id=shard_id,
        recipient_ids=tuple(recipients),
        output_dir=base / chrom / shard_id,
        cpu=cpu,
        chunk_index=chunk_index,
    )


def batch_plan_fixture(jobs, *, max_active=2, pilot_count=0):
    output_root = Path("/virtual/cl1576_batch")
    return types.SimpleNamespace(
        output_root=output_root,
        dispatch_dir=output_root / "_dispatch",
        jobs=tuple(jobs),
        cpus=tuple(sorted({job.cpu for job in jobs})),
        max_active=max_active,
        pilot_count=pilot_count,
        runner_sha256="a" * 64,
        as_dict=lambda: {"schema": cl.BATCH_SCHEMA},
    )


def completed_status(job, *, runner_sha256="a" * 64, parameters_sha256="b" * 64):
    return {
        "schema": cl.STATUS_SCHEMA,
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
        "donor_count": 1964,
        "parameters_sha256": parameters_sha256,
        "runner_sha256": runner_sha256,
        "runner": {"sha256": runner_sha256},
        "cp_binary": {"sha256": cl.CP_BINARY_SHA256},
        "exit_code": 0,
        "launch_error": None,
        "timed_out": False,
        "disk_reserve_hit": False,
        "fold_requested": True,
        "fold_used": True,
        "fold_runtime_verified": True,
        "input_unchanged_after_run": True,
        "expected": {
            "donor_populations": 1964,
            "recipient_count": len(job.recipient_ids),
        },
        "output_sha256": {
            f"cp.{suffix}": "c" * 64 for suffix in lr_sh.CP_ALL_SUFFIXES
        },
        "provenance_manifest_sha256": "d" * 64,
        "log_sha256": "e" * 64,
        "error": None,
    }


class RealFormalPostCPSuccessTests(unittest.TestCase):
    """Read-only post-CP regression over the real formal chr6D pilot."""

    def setUp(self):
        if not REAL_FORMAL_PILOT_DIR.is_dir():
            self.skipTest("real formal chr6D chunk_0001 outputs are absent")

    @staticmethod
    def _snapshot(directory):
        return {
            path.name: (path.stat().st_size, sha(path.read_bytes()))
            for path in sorted(directory.iterdir())
            if path.is_file()
        }

    def _preflight(self):
        preserved = json.loads(
            (REAL_FORMAL_PILOT_DIR / "status.json").read_text(encoding="utf-8")
        )
        resources = lr_sh.ResourceOptions(
            max_address_space_bytes=preserved["resources"]["max_address_space_bytes"],
            min_free_bytes=preserved["resources"]["min_free_bytes"],
            timeout_seconds=preserved["resources"]["timeout_seconds"],
        )
        with mock.patch.object(
            cl,
            "validate_cl_output_target",
            side_effect=lambda path, *args, **kwargs: Path(path),
        ):
            preflight = cl.preflight_shard(
                REAL_FORMAL_MANIFEST,
                REAL_FORMAL_PILOT_DIR,
                cpu=preserved["cpu"],
                resources=resources,
                parameters=cl.default_parameters(),
                chunk_index=1,
            )
        self.assertEqual(list(preflight.cp_argv), preserved["cp_argv"])
        self.assertEqual(list(preflight.command), preserved["command"])
        return preflight, preserved

    def _job(self):
        raw = json.loads(REAL_FORMAL_DISPATCH.read_text(encoding="utf-8"))["jobs"][0]
        return cl.Job(
            index=raw["index"],
            manifest_path=Path(raw["manifest_path"]),
            manifest_sha256=raw["manifest_sha256"],
            chromosome=raw["chromosome"],
            shard_id=raw["shard_id"],
            recipient_ids=tuple(raw["recipient_ids"]),
            output_dir=Path(raw["output_dir"]),
            cpu=raw["cpu"],
            chunk_index=raw["chunk_index"],
        )

    def test_real_formal_pilot_post_cp_status_and_acceptance_read_only(self):
        preflight, preserved = self._preflight()
        job = self._job()
        self.assertEqual(job.output_dir, REAL_FORMAL_PILOT_DIR)
        self.assertEqual(job.manifest_sha256, preflight.shard.manifest_sha256)
        self.assertEqual(job.recipient_ids, preflight.shard.recipient_ids)
        self.assertEqual(job.cpu, preflight.cpu)
        self.assertEqual(job.chunk_index, 1)
        self.assertEqual(preflight.binary["path"], preserved["cp_binary"]["path"])
        self.assertIsInstance(preflight.binary["path"], str)

        before = self._snapshot(REAL_FORMAL_PILOT_DIR)
        old_status_sha = before["status.json"][1]
        overlay = {}
        writes = []
        original_inventory_sha = cl.inventory.sha256
        original_file_sha = cl._sha256_file

        def overlay_inventory_sha(path):
            path = Path(path)
            if path in overlay:
                return sha(overlay[path])
            return original_inventory_sha(path)

        def overlay_file_sha(path):
            path = Path(path)
            if path in overlay:
                return sha(overlay[path])
            return original_file_sha(path)

        def fake_write_exclusive(path, data):
            path = Path(path)
            if path in overlay:
                raise lr_sh.ShardError(f"Refusing to overwrite existing file: {path}")
            overlay[path] = bytes(data)
            writes.append(path)

        def fake_write_json_exclusive(path, value):
            data = lr_sh._json_bytes(value, pretty=True)
            fake_write_exclusive(path, data)
            return sha(data)

        metrics = {
            "exit_code": preserved["exit_code"],
            "timed_out": preserved["timed_out"],
            "disk_reserve_hit": preserved["disk_reserve_hit"],
            "wallclock_seconds": preserved["wallclock_seconds"],
            "disk_free_before_bytes": preserved["disk_free_before_bytes"],
            "disk_free_after_bytes": preserved["disk_free_after_bytes"],
            "launch_skipped": preserved["launch_skipped"],
            "launch_error": preserved["launch_error"],
        }

        with mock.patch.object(cl, "preflight_shard", return_value=preflight), \
             mock.patch.object(
                 cl, "create_cl_output_directory", return_value=preflight.output_dir
             ), \
             mock.patch.object(
                 lr_sh, "_run_process", return_value=metrics
             ) as run_process, \
             mock.patch.object(
                 lr_sh, "_write_exclusive_bytes", side_effect=fake_write_exclusive
             ), \
             mock.patch.object(
                 lr_sh, "_write_json_exclusive", side_effect=fake_write_json_exclusive
             ), \
             mock.patch.object(
                 cl.inventory, "sha256", side_effect=overlay_inventory_sha
             ), \
             mock.patch.object(cl, "_sha256_file", side_effect=overlay_file_sha), \
             mock.patch.object(
                 lr_sh.subprocess,
                 "Popen",
                 side_effect=AssertionError("a real process was launched"),
             ):
            status = cl.execute_shard(
                REAL_FORMAL_MANIFEST,
                REAL_FORMAL_PILOT_DIR,
                cpu=preflight.cpu,
                resources=preflight.resources,
                parameters=cl.default_parameters(),
                chunk_index=1,
            )

        self.assertEqual(run_process.call_count, 1)
        self.assertEqual(run_process.call_args.args[0], preflight.command)
        self.assertEqual(run_process.call_args.kwargs["output_dir"], REAL_FORMAL_PILOT_DIR)
        self.assertEqual(run_process.call_args.kwargs["resources"], preflight.resources)
        self.assertEqual(status["status"], "complete")
        self.assertEqual(self._snapshot(REAL_FORMAL_PILOT_DIR), before)
        self.assertEqual(
            sha((REAL_FORMAL_PILOT_DIR / "status.json").read_bytes()), old_status_sha
        )
        self.assertEqual(preserved["status"], "failed")
        self.assertEqual(preserved["error"], "'str' object has no attribute 'is_symlink'")

        status_path = REAL_FORMAL_PILOT_DIR / "status.json"
        provenance_path = REAL_FORMAL_PILOT_DIR / "provenance.json"
        sums_path = REAL_FORMAL_PILOT_DIR / "SHA256SUMS"
        self.assertEqual(set(overlay), {
            REAL_FORMAL_PILOT_DIR / "donors.list",
            provenance_path,
            status_path,
            sums_path,
        })
        self.assertEqual(set(writes), set(overlay))
        status_bytes = overlay[status_path]
        provenance_bytes = overlay[provenance_path]
        sums_bytes = overlay[sums_path]
        persisted = json.loads(status_bytes.decode("utf-8"))
        self.assertEqual(persisted["status"], "complete")
        self.assertIs(persisted["error"], None)
        self.assertIs(persisted["validated"], True)
        self.assertIs(persisted["runtime_verified"], True)
        self.assertIs(persisted["empar_runtime_verified"], True)
        self.assertIs(persisted["fold_runtime_verified"], True)
        self.assertIs(persisted["input_unchanged_after_run"], True)
        self.assertEqual(persisted["runner_sha256"], preflight.runner_sha256)
        self.assertEqual(
            persisted["parameters_sha256"], cl.default_parameters().sha256()
        )
        self.assertEqual(persisted["manifest_sha256"], job.manifest_sha256)
        self.assertEqual(persisted["chunk_index"], 1)
        self.assertEqual(persisted["cpu"], job.cpu)
        self.assertEqual(persisted["recipient_ids"], list(job.recipient_ids))
        self.assertEqual(
            persisted["log_sha256"],
            sha((REAL_FORMAL_PILOT_DIR / "cp.stdout").read_bytes()),
        )
        self.assertEqual(
            persisted["provenance_manifest_sha256"], sha(provenance_bytes)
        )
        for suffix in lr_sh.CP_ALL_SUFFIXES:
            self.assertEqual(
                persisted["output_sha256"][f"cp.{suffix}"],
                sha((REAL_FORMAL_PILOT_DIR / f"cp.{suffix}").read_bytes()),
            )

        checksums = lr_sh.parse_sha256sums(sums_bytes.decode("utf-8"))
        expected_checksums = {
            "donors.list": sha(overlay[REAL_FORMAL_PILOT_DIR / "donors.list"]),
            "provenance.json": sha(provenance_bytes),
            "status.json": sha(status_bytes),
            "cp.stdout": sha((REAL_FORMAL_PILOT_DIR / "cp.stdout").read_bytes()),
        }
        expected_checksums.update(
            {
                f"cp.{suffix}": sha((REAL_FORMAL_PILOT_DIR / f"cp.{suffix}").read_bytes())
                for suffix in lr_sh.CP_ALL_SUFFIXES
            }
        )
        self.assertEqual(checksums, expected_checksums)

        plan = types.SimpleNamespace(
            runner_sha256=preflight.runner_sha256,
            parameters=cl.default_parameters(),
        )
        original_read_text = Path.read_text

        def overlay_read_text(path_self, *args, **kwargs):
            path = Path(path_self)
            if path in overlay:
                encoding = kwargs.get("encoding")
                if encoding is None and args:
                    encoding = args[0]
                return overlay[path].decode(encoding or "utf-8")
            return original_read_text(path_self, *args, **kwargs)

        with mock.patch.object(Path, "read_text", new=overlay_read_text):
            cl._load_completed_job_status(plan, job)

        # Only combine's per-status validator is exercised here; the preserved
        # formal batch is intentionally failed and no 33-shard combine exists.
        batch = combine.BatchRecord(
            summary_path=REAL_FORMAL_SUMMARY,
            summary_sha256=sha(REAL_FORMAL_SUMMARY.read_bytes()),
            dispatch_path=REAL_FORMAL_DISPATCH,
            dispatch_sha256=sha(REAL_FORMAL_DISPATCH.read_bytes()),
            runner_sha256=preflight.runner_sha256,
            parameters_sha256=cl.default_parameters().sha256(),
            parameters=cl.default_parameters().as_dict(),
            cp_binary_sha256=cl.CP_BINARY_SHA256,
            jobs=(job,),
        )
        combine.validate_completed_status_for_job(persisted, job, batch)
        original_combine_read = combine._read_real_file

        def overlay_combine_read(path, label):
            path = Path(path)
            if path in overlay:
                return overlay[path]
            return original_combine_read(path, label)

        with mock.patch.object(
            combine, "_read_real_file", side_effect=overlay_combine_read
        ):
            record = combine._load_shard_record(job, batch)
        self.assertEqual(record.status_sha256, sha(status_bytes))
        self.assertEqual(record.provenance_sha256, sha(provenance_bytes))
        self.assertEqual(
            record.log_sha256,
            sha((REAL_FORMAL_PILOT_DIR / "cp.stdout").read_bytes()),
        )
        self.assertEqual(
            record.matrix_sha256,
            persisted["output_sha256"]["cp.chunkcounts.out"],
        )


class StatusAndBatchTests(unittest.TestCase):
    def test_completed_status_matches_job_and_hashes(self):
        job = job_fixture()
        status = completed_status(job)
        cl.validate_completed_status(
            status,
            job=job,
            runner_sha256="a" * 64,
            parameters_sha256="b" * 64,
        )
        bad = dict(status)
        bad["status"] = "failed"
        with self.assertRaises(cl.ClError):
            cl.validate_completed_status(
                bad,
                job=job,
                runner_sha256="a" * 64,
                parameters_sha256="b" * 64,
            )
        bad = dict(status)
        bad["output_sha256"] = {}
        with self.assertRaises(cl.ClError):
            cl.validate_completed_status(
                bad,
                job=job,
                runner_sha256="a" * 64,
                parameters_sha256="b" * 64,
            )

    def test_manifest_path_list_parser(self):
        paths = ["/abs/a.json", "/abs/b.json"]
        self.assertEqual(
            cl.parse_manifests_json_bytes(
                json.dumps(paths).encode(), label="batch manifests"
            ),
            tuple(Path(p) for p in paths),
        )
        self.assertEqual(
            cl.parse_manifests_json_bytes(
                json.dumps({"manifests": paths}).encode(), label="batch manifests"
            ),
            tuple(Path(p) for p in paths),
        )
        for bad in (
            json.dumps(["relative.json"]),
            json.dumps(["/abs/a.json", "/abs/a.json"]),
            json.dumps([]),
            json.dumps({"manifests": "not-a-list"}),
        ):
            with self.assertRaises(cl.ClError):
                cl.parse_manifests_json_bytes(
                    bad.encode(), label="batch manifests"
                )

    def test_batch_jobs_reject_duplicates_and_bad_pilot(self):
        jobs = [
            job_fixture(0, shard_id="s1", recipients=("CL0000", "CL0001"), cpu=0),
            job_fixture(1, shard_id="s2", recipients=("CL0002", "CL0003"), cpu=1),
        ]
        with mock.patch.object(lr_sh, "_process_affinity", return_value={0, 1}):
            cl.validate_batch_jobs(
                jobs, cpus=(0, 1), max_active=2, pilot_count=1
            )
            bad_jobs = [
                job_fixture(0, shard_id="s1", recipients=("CL0000", "CL0001"), cpu=0),
                job_fixture(1, shard_id="s2", recipients=("CL0001", "CL0002"), cpu=1),
            ]
            with self.assertRaises(cl.ClError):
                cl.validate_batch_jobs(
                    bad_jobs, cpus=(0, 1), max_active=2, pilot_count=1
                )
            with self.assertRaises(cl.ClError):
                cl.validate_batch_jobs(
                    jobs, cpus=(0, 1), max_active=2, pilot_count=3
                )
            with self.assertRaises(cl.ClError):
                cl.validate_batch_jobs(
                    jobs, cpus=(0, 0), max_active=2, pilot_count=1
                )

    def test_batch_jobs_allow_distinct_prepare_chunks_but_not_duplicates(self):
        shared = Path("/abs/input/chr1A/manifest.json")
        jobs = [
            job_fixture(
                0,
                shard_id="chunk_0001",
                recipients=("CL0000", "CL0001"),
                cpu=0,
                chunk_index=1,
                manifest_path=shared,
            ),
            job_fixture(
                1,
                shard_id="chunk_0002",
                recipients=("CL0002", "CL0003"),
                cpu=1,
                chunk_index=2,
                manifest_path=shared,
            ),
        ]
        with mock.patch.object(lr_sh, "_process_affinity", return_value={0, 1}):
            cl.validate_batch_jobs(jobs, cpus=(0, 1), max_active=2, pilot_count=1)
        duplicate = list(jobs)
        duplicate[1] = job_fixture(
            1,
            shard_id="chunk_0002",
            recipients=("CL0002", "CL0003"),
            cpu=1,
            chunk_index=1,
            manifest_path=shared,
        )
        with mock.patch.object(lr_sh, "_process_affinity", return_value={0, 1}):
            with self.assertRaises(cl.ClError):
                cl.validate_batch_jobs(
                    duplicate, cpus=(0, 1), max_active=2, pilot_count=1
                )
        mixed = list(jobs)
        mixed[1] = job_fixture(
            1,
            shard_id="chunk_0002",
            recipients=("CL0002", "CL0003"),
            cpu=1,
            chunk_index=None,
            manifest_path=shared,
        )
        with mock.patch.object(lr_sh, "_process_affinity", return_value={0, 1}):
            with self.assertRaises(cl.ClError):
                cl.validate_batch_jobs(
                    mixed, cpus=(0, 1), max_active=2, pilot_count=1
                )

    def test_batch_precreates_unique_chromosome_parents_before_dispatch(self):
        jobs = [
            job_fixture(0, chrom="chr1A", shard_id="s1", cpu=0),
            job_fixture(1, chrom="chr1A", shard_id="s2", cpu=1),
            job_fixture(2, chrom="chr1B", shard_id="s1", cpu=0),
        ]
        plan = batch_plan_fixture(jobs)
        created = []
        seen_at_dispatch = []

        def create(path, label):
            path = Path(path)
            created.append(path)
            return path

        def schedule(jobs, **kwargs):
            seen_at_dispatch.append(
                [
                    path
                    for path in created
                    if path.parent == plan.output_root
                    and path.name.startswith("chr")
                ]
            )
            indices = [job.index for job in jobs]
            return {
                "complete": True,
                "launched": list(indices),
                "accepted": list(indices),
                "failed": [],
                "reasons": [],
            }

        with mock.patch.object(cl, "_sha256_file", return_value=plan.runner_sha256), \
             mock.patch.object(
                 cl, "create_cl_output_directory", side_effect=create
             ), \
             mock.patch.object(lr_sh, "_write_json_exclusive", return_value="b" * 64), \
             mock.patch.object(cl, "schedule_jobs", side_effect=schedule):
            summary = cl.run_batch(plan, poll_interval=0.0)

        expected = [
            plan.output_root / "chr1A",
            plan.output_root / "chr1B",
        ]
        self.assertEqual(
            [
                path
                for path in created
                if path.parent == plan.output_root
                and path.name.startswith("chr")
            ],
            expected,
        )
        self.assertEqual(seen_at_dispatch, [expected])
        self.assertNotIn(plan.output_root / "chr1A" / "s1", created)
        self.assertEqual(summary["status"], "complete")

    def test_batch_refuses_existing_chromosome_parent_before_dispatch(self):
        jobs = [job_fixture(0, chrom="chr1A", shard_id="s1", cpu=0)]
        plan = batch_plan_fixture(jobs)
        existing = plan.output_root / "chr1A"
        created = []

        def create(path, label):
            path = Path(path)
            if path == existing:
                raise cl.ClError(f"{label} already exists: {path}")
            created.append(path)
            return path

        with mock.patch.object(cl, "_sha256_file", return_value=plan.runner_sha256), \
             mock.patch.object(
                 cl, "create_cl_output_directory", side_effect=create
             ), \
             mock.patch.object(
                 lr_sh, "_write_json_exclusive", return_value="b" * 64
             ) as write_json, \
             mock.patch.object(cl, "schedule_jobs") as schedule:
            with self.assertRaisesRegex(cl.ClError, "already exists"):
                cl.run_batch(plan, poll_interval=0.0)
        schedule.assert_not_called()
        write_json.assert_not_called()
        self.assertEqual(created, [plan.output_root])

    def test_batch_cpu_selection_uses_distinct_allowed_cores(self):
        with mock.patch.object(lr_sh, "_process_affinity", return_value={1, 2, 3}):
            self.assertEqual(cl.select_batch_cpus(None, 2), (1, 2))
            self.assertEqual(cl.select_batch_cpus((2, 1, 3), 2), (2, 1))
            with self.assertRaises(cl.ClError):
                cl.select_batch_cpus((2, 2), 2)

    def test_batch_launch_binds_job_cpu_and_memory_limit(self):
        plan = types.SimpleNamespace(
            resources=cl.lr_sh.ResourceOptions(
                max_address_space_bytes=2 * 1024**3
            )
        )
        job = job_fixture(0, shard_id="s1", cpu=3)
        log_handle = mock.MagicMock()
        process = mock.MagicMock()
        with mock.patch.object(Path, "open", return_value=log_handle), \
             mock.patch.object(cl.subprocess, "Popen", return_value=process) as popen:
            cl._batch_launch(plan, job, Path("/virtual/resources.log"))
        command = popen.call_args.args[0]
        self.assertEqual(command[command.index("--cpu") + 1], "3")
        self.assertEqual(
            command[command.index("--max-address-space-gib") + 1], "2.0"
        )

    def test_batch_launch_passes_chunk_index_only_for_prepare_chunks(self):
        plan = types.SimpleNamespace(resources=cl.lr_sh.ResourceOptions())
        log_handle = mock.MagicMock()
        process = mock.MagicMock()
        chunk_job = job_fixture(0, shard_id="chunk_0001", chunk_index=1)
        with mock.patch.object(Path, "open", return_value=log_handle), \
             mock.patch.object(cl.subprocess, "Popen", return_value=process) as popen:
            launched = cl._batch_launch(plan, chunk_job, Path("/virtual/batch.log"))
        self.assertIs(launched, process)
        command = popen.call_args.args[0]
        self.assertEqual(command[command.index("--chunk-index") + 1], "1")
        log_handle.close.assert_called_once()
        custom_job = job_fixture(0, shard_id="s1", chunk_index=None)
        with mock.patch.object(Path, "open", return_value=log_handle), \
             mock.patch.object(cl.subprocess, "Popen", return_value=process) as popen:
            cl._batch_launch(plan, custom_job, Path("/virtual/custom.log"))
        self.assertNotIn("--chunk-index", popen.call_args.args[0])

    def test_scheduler_stops_launching_after_failure_and_drains_active(self):
        jobs = [
            job_fixture(0, shard_id="s1", cpu=0),
            job_fixture(1, shard_id="s2", cpu=1),
            job_fixture(2, shard_id="s3", cpu=0),
        ]

        class FakeProcess:
            def __init__(self, exit_code, complete_on_poll):
                self.exit_code = exit_code
                self.complete_on_poll = complete_on_poll
                self.calls = 0

            def poll(self):
                self.calls += 1
                if self.calls >= self.complete_on_poll:
                    return self.exit_code
                return None

        launched = []
        accepted = []

        def launch(job):
            launched.append(job.index)
            if job.index == 0:
                return FakeProcess(7, 1)
            return FakeProcess(0, 3 + job.index)

        def accept(job):
            accepted.append(job.index)

        result = cl.schedule_jobs(
            jobs,
            max_active=2,
            launch=launch,
            accept=accept,
            poll_interval=0.0,
            sleep=lambda _: None,
        )
        self.assertEqual(launched, [0, 1])
        self.assertEqual(result["failed"], [0])
        self.assertEqual(accepted, [1])
        self.assertEqual(result["launched"], launched)
        self.assertFalse(result["complete"])

    def test_scheduler_never_runs_two_jobs_on_one_cpu(self):
        jobs = [
            job_fixture(0, shard_id="s1", cpu=0),
            job_fixture(1, shard_id="s2", cpu=1),
            job_fixture(2, shard_id="s3", cpu=0),
        ]

        class FakeProcess:
            def __init__(self, complete_on_poll):
                self.complete_on_poll = complete_on_poll
                self.calls = 0

            def poll(self):
                self.calls += 1
                return 0 if self.calls >= self.complete_on_poll else None

        active_cpus = set()
        max_seen = 0
        launched = []

        def launch(job):
            self.assertNotIn(job.cpu, active_cpus)
            active_cpus.add(job.cpu)
            launched.append(job.index)
            return FakeProcess(2 + len(launched))

        def accept(job):
            active_cpus.discard(job.cpu)
            max_seen = len(active_cpus)  # noqa: F841

        result = cl.schedule_jobs(
            jobs,
            max_active=2,
            launch=launch,
            accept=accept,
            poll_interval=0.0,
            sleep=lambda _: None,
        )
        self.assertTrue(result["complete"])
        self.assertEqual(launched, [0, 1, 2])

    def test_scheduler_accept_failure_is_a_failure_and_stops_new_launches(self):
        jobs = [
            job_fixture(0, shard_id="s1", cpu=0),
            job_fixture(1, shard_id="s2", cpu=1),
            job_fixture(2, shard_id="s3", cpu=0),
        ]

        class FakeProcess:
            def __init__(self, complete_on_poll):
                self.complete_on_poll = complete_on_poll
                self.calls = 0

            def poll(self):
                self.calls += 1
                return 0 if self.calls >= self.complete_on_poll else None

        launched = []

        def launch(job):
            launched.append(job.index)
            return FakeProcess(2 + job.index)

        def accept(job):
            if job.index == 0:
                raise cl.ClError("status not complete")

        result = cl.schedule_jobs(
            jobs,
            max_active=2,
            launch=launch,
            accept=accept,
            poll_interval=0.0,
            sleep=lambda _: None,
        )
        self.assertEqual(launched, [0, 1])
        self.assertEqual(result["failed"], [0])
        self.assertEqual(result["accepted"], [1])


if __name__ == "__main__":
    unittest.main(verbosity=2)
