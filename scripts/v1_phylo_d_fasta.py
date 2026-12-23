#!/usr/bin/env python
"""Extend the frozen V1_phylo D 4DTv matrix to the corrected D tree samples.

The existing 58run D matrix (219744 sites in 5270 old tree samples) is a frozen
control.  This runner keeps that site order and those 5270 sequences exactly,
and derives the 364 added tree samples from the existing main_v1 D-arm BEDs.
Only the corrected sample lists authored elsewhere are consumed; no sample or
ddLineage classification is implemented here.

The three corrected lists live under D_L1/samples/ and are read in their actual
order.  The output is D_L1/fourdtv/D.4dtv.fa, plus per-sample, per-new-tip, old
identity, site-row, check, summary, and completion audit files.  Old site rows
come from the already verified per-arm sites.tsv and are mapped to main_v1 BED
row indices through the verified main_v1 PVAR/BIM row alignment, validating
arm, position, ID, and A1/A2 orientation.  These old sites.tsv files do not
persist a main-BIM row column; both the sites.tsv data-row index and the
derived main row index are recorded.

Run from the repository with the full absolute run directory.  The default
stage is read-only preflight.  Execution is explicit and refuses overwrite or
partial output.  This module writes no progress logs and no production output
unless --stage execute is supplied.

Usage::

    python scripts/v1_phylo_d_fasta.py \
        --run-dir /data/home/tusr1/01projects/vmap4/22popstruct.genome/58run_v1_phylo \
        --stage preflight
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Sequence

for _thread_var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ.setdefault(_thread_var, "1")
sys.dont_write_bytecode = True

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts import v1_phylo_4dtv as base  # noqa: E402
import numpy as np  # noqa: E402

SUBGENOME = "D"
D_DIR_NAME = "D_L1"
OUT_DIR_NAME = "fourdtv"
DEFAULT_MAIN_V1 = base.DEFAULT_MAIN_V1
DONE_SCHEMA = "v1_phylo_d_fasta.v1"
SUMMARY_SCHEMA = "v1_phylo_d_fasta.summary.v1"

SAMPLE_AUDIT_COLUMNS = (
    "subgenome",
    "order",
    "sample",
    "n_sites",
    "n_N",
    "n_acgt",
    "all_N",
    "role",
    "old_tree_member",
)
SHARED_IDENTITY_COLUMNS = (
    "new_order",
    "sample",
    "old_order",
    "old_sha256",
    "new_sha256",
    "n_sites",
    "n_N",
    "identical",
)
SITE_AUDIT_COLUMNS = (
    "site_order",
    "arm",
    "sites_tsv_row",
    "arm_site_order",
    "main_bim_row",
    "id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "a1",
    "a2",
    "a1_is_ref",
)
NEW_TIP_COLUMNS = (
    "new_order",
    "sample",
    "role",
    "n_sites",
    "n_N",
    "n_acgt",
    "all_N",
) + tuple(f"{base.arm_name(number)}_n_N" for number in base.SUBGENOME_ARMS[SUBGENOME])

OLD_GROUP_FILES = (
    "done.json",
    "D.4dtv.fa",
    "D.4dtv.sites.txt",
    "D.checks.tsv",
    "D.sample_audit.tsv",
    "D.site_audit.tsv",
    "D.summary.json",
)
OLD_ARM_FILES = ("done.json", "sites.tsv", "sites.txt")
OUTPUT_FILES = (
    "D.4dtv.fa",
    "D.4dtv.sites.txt",
    "D.sample_audit.tsv",
    "D.shared_GT_identity.tsv",
    "D.new_tip_GT_audit.tsv",
    "D.site_audit.tsv",
    "D.checks.tsv",
    "D.summary.json",
)


@dataclass(frozen=True)
class Expectations:
    """Frozen D contract.  Tests may pass a small synthetic contract."""

    old_tree_samples: int = 5270
    old_core_samples: int = 5036
    old_outgroup_samples: int = 234
    sites: int = 219744
    ingroup_samples: int = 5275
    outgroup_samples: int = 359
    tree_samples: int = 5634
    added_samples: int = 364
    added_ingroup_samples: int = 5
    added_outgroup_samples: int = 359


DEFAULT_EXPECTATIONS = Expectations()


@dataclass(frozen=True)
class UsableSite:
    """One verified usable site from an old arm sites.tsv."""

    arm: str
    arm_number: int
    arm_site_order: int
    sites_tsv_row: int
    pos: int
    ident: str
    ref: str
    alt: str


@dataclass(frozen=True)
class MappedSite:
    """A usable site mapped to an exact main_v1 BED/BIM row."""

    site: UsableSite
    group_order: int
    row_index: int
    a1: str
    a2: str
    a1_is_ref: bool


@dataclass
class OldDControl:
    """Verified frozen old D increment and the data needed to reuse it."""

    group_done: dict
    arm_dones: dict[int, dict]
    arm_inputs: dict[int, dict]
    samples: tuple[str, ...]
    n_n: tuple[int, ...]
    site_list_bytes: bytes
    site_ids: tuple[str, ...]
    seq_offsets: dict[str, int]
    seq_shas: dict[str, str]
    site_list_sha256: str
    fasta_sha256: str


@dataclass
class DPlan:
    """Read-only preparation result; output writing uses only this object."""

    run_dir: Path
    d_dir: Path
    samples_dir: Path
    out_dir: Path
    main_v1_dir: Path
    arms: tuple[int, ...]
    expectations: Expectations
    ingroup: tuple[str, ...]
    outgroup: tuple[str, ...]
    tree: tuple[str, ...]
    old: OldDControl
    old_group_done: dict
    initial_snapshot: dict
    added_ids: tuple[str, ...]
    added_sequences: np.ndarray
    added_per_arm_n: np.ndarray
    total_n_by_sample: dict[str, int]
    mapped_sites: list[MappedSite]
    site_counts_by_arm: dict[str, int]
    site_list_bytes: bytes
    script_sha256: str


def _require_directory(path: Path, label: str) -> Path:
    if not path.is_absolute():
        raise base.Refusal(f"{label} must be an absolute path: {path}")
    if path.is_symlink() or not path.is_dir():
        raise base.Refusal(f"{label} must be a real directory: {path}")
    resolved = path.resolve(strict=True)
    if resolved != path:
        raise base.Refusal(f"{label} is not canonical: {path} -> {resolved}")
    if path.stat().st_uid != os.getuid():
        raise base.Refusal(f"{label} owner differs from current uid: {path}")
    return resolved


def _old_group_dir(run_dir: Path) -> Path:
    return run_dir / OUT_DIR_NAME / "by_group" / SUBGENOME


def _old_arm_dir(run_dir: Path, number: int) -> Path:
    return run_dir / OUT_DIR_NAME / "by_arm" / base.arm_name(number)


def _assert_output_absent(out_dir: Path) -> None:
    if out_dir.is_symlink():
        raise base.Refusal(f"output target must not be a symlink: {out_dir}")
    if out_dir.exists():
        if not out_dir.is_dir():
            raise base.Refusal(f"output target is not a directory: {out_dir}")
        entries = list(out_dir.iterdir())
        if entries:
            raise base.Refusal(
                f"output directory is not empty; refusing overwrite: {out_dir}"
            )


def _all_checks_ok(done: dict, label: str) -> None:
    checks = done.get("checks")
    if not isinstance(checks, list) or not checks:
        raise base.Refusal(f"{label}: missing completion checks")
    if not all(item.get("ok") is True for item in checks):
        raise base.Refusal(f"{label}: completion checks are not all successful")


def _load_json(path: Path, label: str) -> dict:
    if not path.is_file():
        raise base.Refusal(f"{label} is missing: {path}")
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise base.Refusal(f"{label} is unreadable or corrupt: {path}: {exc}") from exc
    if not isinstance(data, dict):
        raise base.Refusal(f"{label} must contain a JSON object: {path}")
    return data


def _load_new_lists(
    samples_dir: Path, expectations: Expectations
) -> tuple[tuple[str, ...], tuple[str, ...], tuple[str, ...]]:
    ingroup = base._read_id_file(samples_dir / "D.ingroup.txt", "D.ingroup")
    outgroup = base._read_id_file(samples_dir / "D.outgroup.txt", "D.outgroup")
    tree = base._read_id_file(samples_dir / "D.tree.txt", "D.tree")
    if len(ingroup) != expectations.ingroup_samples:
        raise base.Refusal(
            f"D.ingroup count {len(ingroup)} != expected {expectations.ingroup_samples}"
        )
    if len(outgroup) != expectations.outgroup_samples:
        raise base.Refusal(
            f"D.outgroup count {len(outgroup)} != expected {expectations.outgroup_samples}"
        )
    if len(tree) != expectations.tree_samples:
        raise base.Refusal(
            f"D.tree count {len(tree)} != expected {expectations.tree_samples}"
        )
    ingroup_set = frozenset(ingroup)
    outgroup_set = frozenset(outgroup)
    tree_set = frozenset(tree)
    if ingroup_set & outgroup_set:
        raise base.Refusal(
            "D.ingroup and D.outgroup overlap: "
            + ", ".join(sorted(ingroup_set & outgroup_set)[:5])
        )
    if tree_set != ingroup_set | outgroup_set:
        missing = sorted((ingroup_set | outgroup_set) - tree_set)[:5]
        extra = sorted(tree_set - (ingroup_set | outgroup_set))[:5]
        raise base.Refusal(
            "D.tree must equal D.ingroup union D.outgroup; "
            f"missing={missing}, extra={extra}"
        )
    return ingroup, outgroup, tree


def _read_group_sample_audit(
    path: Path, expected_sites: int
) -> tuple[tuple[str, ...], tuple[int, ...]]:
    if not path.is_file():
        raise base.Refusal(f"old group sample audit is missing: {path}")
    samples: list[str] = []
    n_counts: list[int] = []
    seen: set[str] = set()
    with path.open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != base.SAMPLE_GROUP_COLUMNS:
            raise base.Refusal(f"{path}: unexpected group sample audit columns")
        for row in reader:
            if row.get("subgenome") != SUBGENOME:
                raise base.Refusal(f"{path}: unexpected subgenome in sample audit")
            try:
                order = int(row["order"])
                n_sites = int(row["n_sites"])
                n_n = int(row["n_N"])
                n_acgt = int(row["n_acgt"])
                all_n = int(row["all_N"])
            except (TypeError, ValueError) as exc:
                raise base.Refusal(f"{path}: invalid numeric sample audit row") from exc
            if order != len(samples):
                raise base.Refusal(f"{path}: non-contiguous sample order {order}")
            sample = row.get("sample", "")
            if not sample or sample in seen:
                raise base.Refusal(f"{path}: invalid or duplicate sample {sample!r}")
            if n_sites != expected_sites:
                raise base.Refusal(
                    f"{path}: sample {sample} n_sites {n_sites} != {expected_sites}"
                )
            if n_n < 0 or n_acgt < 0 or n_n + n_acgt != n_sites:
                raise base.Refusal(
                    f"{path}: sample {sample} N/ACGT counts do not sum to n_sites"
                )
            if all_n != int(n_n == n_sites):
                raise base.Refusal(f"{path}: sample {sample} all_N flag is inconsistent")
            if all_n:
                raise base.Refusal(f"{path}: old sample {sample} is all-N")
            seen.add(sample)
            samples.append(sample)
            n_counts.append(n_n)
    if not samples:
        raise base.Refusal(f"{path}: empty group sample audit")
    return tuple(samples), tuple(n_counts)


def _site_list_ids(payload: bytes, label: str) -> tuple[str, ...]:
    try:
        text = payload.decode("ascii")
    except UnicodeDecodeError as exc:
        raise base.Refusal(f"{label}: site list is not ASCII") from exc
    lines = text.splitlines()
    if not lines:
        raise base.Refusal(f"{label}: site list is empty")
    if any(not line or line != line.strip() for line in lines):
        raise base.Refusal(f"{label}: site list contains a blank or padded line")
    if len(lines) != len(set(lines)):
        raise base.Refusal(f"{label}: duplicate site ID in site list")
    return tuple(lines)


def _verify_meta(path: Path, meta: Any, label: str) -> None:
    if not isinstance(meta, dict):
        raise base.Refusal(f"{label}: output metadata is missing")
    if not path.is_file():
        raise base.Refusal(f"{label}: file is missing: {path}")
    if path.stat().st_size != meta.get("bytes"):
        raise base.Refusal(f"{label}: byte count mismatch: {path}")
    if base.sha256_file(path) != meta.get("sha256"):
        raise base.Refusal(f"{label}: SHA-256 mismatch: {path}")


def _parse_arm_sites(
    run_dir: Path, number: int, arm_done: dict, expected_usable: int
) -> tuple[UsableSite, ...]:
    arm = base.arm_name(number)
    arm_dir = _old_arm_dir(run_dir, number)
    sites_path = arm_dir / "sites.tsv"
    list_path = arm_dir / "sites.txt"
    _verify_meta(sites_path, arm_done.get("outputs", {}).get("sites.tsv"), f"{arm} sites.tsv")
    _verify_meta(list_path, arm_done.get("outputs", {}).get("sites.txt"), f"{arm} sites.txt")
    usable_sites: list[UsableSite] = []
    usable_order = 0
    with sites_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != base.SITE_COLUMNS:
            raise base.Refusal(f"{sites_path}: unexpected site table columns")
        for data_row, row in enumerate(reader, 1):
            raw_usable = row.get("usable")
            if raw_usable not in ("0", "1"):
                raise base.Refusal(f"{sites_path}:{data_row + 1}: invalid usable flag")
            try:
                chrom = int(row.get("chrom", ""))
                pos = int(row.get("pos", ""))
            except (TypeError, ValueError) as exc:
                raise base.Refusal(f"{sites_path}:{data_row + 1}: invalid chrom/pos") from exc
            ident = row.get("id", "")
            ref = row.get("ref", "")
            alt = row.get("alt", "")
            if row.get("arm") != arm:
                raise base.Refusal(f"{sites_path}:{data_row + 1}: wrong arm")
            if chrom != number or pos <= 0 or ident != f"{number}-{pos}":
                raise base.Refusal(
                    f"{sites_path}:{data_row + 1}: arm/position/ID are inconsistent"
                )
            if ref not in base.ACGT or alt not in base.ACGT or ref == alt:
                raise base.Refusal(
                    f"{sites_path}:{data_row + 1}: invalid biallelic REF/ALT"
                )
            if raw_usable == "1":
                usable_sites.append(
                    UsableSite(
                        arm=arm,
                        arm_number=number,
                        arm_site_order=usable_order,
                        sites_tsv_row=data_row,
                        pos=pos,
                        ident=ident,
                        ref=ref,
                        alt=alt,
                    )
                )
                usable_order += 1
    list_ids = _site_list_ids(list_path.read_bytes(), f"{arm} sites.txt")
    if list_ids != tuple(site.ident for site in usable_sites):
        raise base.Refusal(
            f"{arm}: sites.txt is not exactly the usable sites.tsv rows in order"
        )
    if len(usable_sites) != expected_usable:
        raise base.Refusal(
            f"{arm}: usable site count {len(usable_sites)} != arm done count {expected_usable}"
        )
    return tuple(usable_sites)


def _fasta_index(
    path: Path, tree_ids: Sequence[str], expected_sites: int
) -> tuple[dict[str, int], dict[str, str]]:
    """Index one-line FASTA records after structural verification."""
    offsets: dict[str, int] = {}
    shas: dict[str, str] = {}
    with path.open("rb") as handle:
        for sample in tree_ids:
            expected_header = f">{sample}\n".encode("utf-8")
            header = handle.readline()
            if header != expected_header:
                raise base.Refusal(f"{path}: FASTA header/order mismatch at {sample}")
            offset = handle.tell()
            sequence_line = handle.readline()
            if not sequence_line.endswith(b"\n"):
                raise base.Refusal(f"{path}: sequence for {sample} has no newline")
            sequence = sequence_line[:-1]
            if len(sequence) != expected_sites:
                raise base.Refusal(
                    f"{path}: sequence for {sample} has length {len(sequence)} != {expected_sites}"
                )
            offsets[sample] = offset
            shas[sample] = hashlib.sha256(sequence).hexdigest()
        if handle.read(1):
            raise base.Refusal(f"{path}: extra FASTA content")
    return offsets, shas


def _verify_old_group(
    run_dir: Path, main_v1_dir: Path, expectations: Expectations
) -> OldDControl:
    group_dir = _old_group_dir(run_dir)
    done = base._verify_done(
        group_dir,
        "done.json",
        base.GROUP_SCHEMA,
        SUBGENOME,
        "subgenome",
    )
    if done is None:
        raise base.Refusal(f"old D group is incomplete: {group_dir}")
    _all_checks_ok(done, f"{group_dir}/done.json")
    expected_arms = [base.arm_name(number) for number in base.SUBGENOME_ARMS[SUBGENOME]]
    if done.get("arms") != expected_arms:
        raise base.Refusal(f"{group_dir}/done.json: unexpected D arm list")
    if done.get("tree_samples") != expectations.old_tree_samples:
        raise base.Refusal(
            f"{group_dir}/done.json: tree_samples {done.get('tree_samples')} != "
            f"{expectations.old_tree_samples}"
        )
    if done.get("core_samples") != expectations.old_core_samples:
        raise base.Refusal(
            f"{group_dir}/done.json: core_samples {done.get('core_samples')} != "
            f"{expectations.old_core_samples}"
        )
    if done.get("outgroup_samples") != expectations.old_outgroup_samples:
        raise base.Refusal(
            f"{group_dir}/done.json: outgroup_samples {done.get('outgroup_samples')} != "
            f"{expectations.old_outgroup_samples}"
        )
    if done.get("usable_sites") != expectations.sites:
        raise base.Refusal(
            f"{group_dir}/done.json: usable_sites {done.get('usable_sites')} != "
            f"{expectations.sites}"
        )
    old_counts = done.get("counts")
    if not isinstance(old_counts, dict):
        raise base.Refusal(f"{group_dir}/done.json: missing counts object")
    if old_counts.get("usable_sites") != expectations.sites:
        raise base.Refusal(f"{group_dir}/done.json: counts.usable_sites mismatch")
    if old_counts.get("all_N_leaves") != 0:
        raise base.Refusal(f"{group_dir}/done.json: old all_N_leaves is not zero")
    old_script_sha = base.sha256_file(Path(base.__file__))
    if done.get("script_sha256") != old_script_sha:
        raise base.Refusal(f"{group_dir}/done.json: old 4dtv script SHA changed")

    samples, n_n = _read_group_sample_audit(
        group_dir / "D.sample_audit.tsv", expectations.sites
    )
    if len(samples) != expectations.old_tree_samples:
        raise base.Refusal(
            f"{group_dir}/D.sample_audit.tsv: sample count {len(samples)} != "
            f"{expectations.old_tree_samples}"
        )
    site_bytes = (group_dir / "D.4dtv.sites.txt").read_bytes()
    site_ids = _site_list_ids(site_bytes, f"{group_dir}/D.4dtv.sites.txt")
    if len(site_ids) != expectations.sites:
        raise base.Refusal(
            f"{group_dir}/D.4dtv.sites.txt: site count {len(site_ids)} != {expectations.sites}"
        )

    old_fasta_meta = done.get("outputs", {}).get("D.4dtv.fa")
    fasta_path = group_dir / "D.4dtv.fa"
    if old_fasta_meta is None:
        raise base.Refusal(f"{group_dir}/done.json: missing D.4dtv.fa output record")
    fasta_check = base._verify_final_fasta(
        fasta_path,
        samples,
        expectations.sites,
        n_n,
        label=f"{group_dir}/D.4dtv.fa",
    )
    if (
        fasta_check["sha256"] != old_fasta_meta.get("sha256")
        or fasta_check["bytes"] != old_fasta_meta.get("bytes")
    ):
        raise base.Refusal(f"{group_dir}/D.4dtv.fa: SHA/size differs from old done.json")
    offsets, seq_shas = _fasta_index(fasta_path, samples, expectations.sites)

    arm_dones: dict[int, dict] = {}
    arm_inputs: dict[int, dict] = {}
    for number in base.SUBGENOME_ARMS[SUBGENOME]:
        arm = base.arm_name(number)
        arm_dir = _old_arm_dir(run_dir, number)
        arm_done = _load_json(arm_dir / "done.json", f"{arm}/done.json")
        if arm_done.get("schema") != base.ARM_SCHEMA or arm_done.get("status") != "complete":
            raise base.Refusal(f"{arm}/done.json: invalid arm completion marker")
        if arm_done.get("arm") != arm or arm_done.get("arm_number") != number:
            raise base.Refusal(f"{arm}/done.json: arm identity mismatch")
        if arm_done.get("subgenome") != SUBGENOME:
            raise base.Refusal(f"{arm}/done.json: subgenome mismatch")
        _all_checks_ok(arm_done, f"{arm}/done.json")
        if arm_done.get("script_sha256") != old_script_sha:
            raise base.Refusal(f"{arm}/done.json: old 4dtv script SHA changed")
        if done.get("arm_run_fingerprints", {}).get(arm) != arm_done.get("run_fingerprint"):
            raise base.Refusal(f"{arm}/done.json: arm run fingerprint differs from group")
        expected_usable = arm_done.get("counts", {}).get("usable_sites")
        if not isinstance(expected_usable, int):
            raise base.Refusal(f"{arm}/done.json: usable_sites is missing")
        _verify_meta(
            arm_dir / "sites.tsv",
            arm_done.get("outputs", {}).get("sites.tsv"),
            f"{arm}/sites.tsv",
        )
        _verify_meta(
            arm_dir / "sites.txt",
            arm_done.get("outputs", {}).get("sites.txt"),
            f"{arm}/sites.txt",
        )
        paths = base.resolve_arm_paths(
            base.arm_paths(number, run_dir, run_dir / "v1_phylo", main_v1_dir)
        )
        current_inputs = base._arm_input_fingerprints(paths)
        if arm_done.get("input_fingerprints") != current_inputs:
            raise base.Refusal(
                f"{arm}/done.json: current arm input fingerprints differ from old done.json"
            )
        arm_dones[number] = arm_done
        arm_inputs[number] = current_inputs

    expected_group_inputs = base._group_input_fingerprints(
        run_dir, base.SUBGENOME_ARMS[SUBGENOME], arm_dones
    )
    if done.get("input_fingerprints") != expected_group_inputs:
        raise base.Refusal(f"{group_dir}/done.json: current group input fingerprints differ")

    return OldDControl(
        group_done=done,
        arm_dones=arm_dones,
        arm_inputs=arm_inputs,
        samples=samples,
        n_n=n_n,
        site_list_bytes=site_bytes,
        site_ids=site_ids,
        seq_offsets=offsets,
        seq_shas=seq_shas,
        site_list_sha256=base.sha256_file(group_dir / "D.4dtv.sites.txt"),
        fasta_sha256=str(old_fasta_meta.get("sha256")),
    )


def _input_snapshot(
    run_dir: Path,
    samples_dir: Path,
    main_v1_dir: Path,
    arms: Sequence[int],
) -> dict:
    snapshot: dict[str, Any] = {
        "sample_lists": {},
        "old_group": {},
        "old_arms": {},
        "arm_inputs": {},
        "old_script": {},
    }
    for name in ("D.ingroup.txt", "D.outgroup.txt", "D.tree.txt"):
        snapshot["sample_lists"][name] = base._file_fingerprint(
            samples_dir / name, label=f"D tree layer {name}", force_content_sha=True
        )
    group_dir = _old_group_dir(run_dir)
    for name in OLD_GROUP_FILES:
        snapshot["old_group"][name] = base._file_fingerprint(
            group_dir / name, label=f"old D group {name}"
        )
    for number in arms:
        arm = base.arm_name(number)
        arm_dir = _old_arm_dir(run_dir, number)
        snapshot["old_arms"][arm] = {
            name: base._file_fingerprint(
                arm_dir / name, label=f"old {arm} {name}"
            )
            for name in OLD_ARM_FILES
        }
        paths = base.resolve_arm_paths(
            base.arm_paths(number, run_dir, run_dir / "v1_phylo", main_v1_dir)
        )
        snapshot["arm_inputs"][arm] = base._arm_input_fingerprints(paths)
    snapshot["old_script"]["v1_phylo_4dtv.py"] = base._file_fingerprint(
        Path(base.__file__), label="old 4dtv script"
    )
    return snapshot


def _assert_snapshot_stable(
    initial: dict,
    run_dir: Path,
    samples_dir: Path,
    main_v1_dir: Path,
    arms: Sequence[int],
) -> None:
    current = _input_snapshot(run_dir, samples_dir, main_v1_dir, arms)
    if current != initial:
        raise base.Refusal(
            "an input sample list, old D output, old arm output, or main_v1 input "
            "changed during the run"
        )
    arm_inputs = current["arm_inputs"]
    if not isinstance(arm_inputs, dict) or len(arm_inputs) != len(arms):
        raise base.Refusal("incomplete current arm input snapshot")


def _parse_all_sites(
    run_dir: Path, arms: Sequence[int], old: OldDControl
) -> tuple[list[UsableSite], dict[str, int]]:
    sites: list[UsableSite] = []
    counts: dict[str, int] = {}
    for number in arms:
        arm = base.arm_name(number)
        arm_done = old.arm_dones[number]
        expected_usable = arm_done.get("counts", {}).get("usable_sites")
        if not isinstance(expected_usable, int):
            raise base.Refusal(f"{arm}/done.json: usable_sites is missing")
        arm_sites = _parse_arm_sites(run_dir, number, arm_done, expected_usable)
        counts[arm] = len(arm_sites)
        sites.extend(arm_sites)
    if tuple(site.ident for site in sites) != old.site_ids:
        raise base.Refusal(
            "concatenated per-arm sites.txt order is not the frozen old group site order"
        )
    return sites, counts


def _decode_arm(
    run_dir: Path,
    main_v1_dir: Path,
    number: int,
    arm_index: int,
    group_start: int,
    total_sites: int,
    arm_sites: Sequence[UsableSite],
    tree_set: frozenset[str],
    added_ids: Sequence[str],
    sequences: np.ndarray,
    per_arm_n: np.ndarray,
) -> list[MappedSite]:
    arm = base.arm_name(number)
    paths = base.arm_paths(number, run_dir, run_dir / "v1_phylo", main_v1_dir)
    fam, psam, _ = base._read_plink_samples(paths)
    missing = sorted(tree_set - set(fam))
    if missing:
        raise base.Refusal(
            f"{arm}: main_v1 FAM/PSAM is missing {len(missing)} D.tree samples; "
            f"first={missing[:5]}"
        )
    wanted_by_pos: dict[int, int] = {}
    for index, site in enumerate(arm_sites):
        if site.pos in wanted_by_pos:
            raise base.Refusal(f"{arm}: duplicate usable site position {site.pos}")
        wanted_by_pos[site.pos] = index
    found: list[tuple[int, str, str] | None] = [None] * len(arm_sites)
    n_variants = 0
    with base.open_text(paths.main_pvar, label=f"{arm} main PVAR") as pvar_handle, paths.main_bim.open(
        encoding="utf-8"
    ) as bim_handle:
        for line in pvar_handle:
            if not line or line.isspace() or line.startswith("#"):
                continue
            bim_line = bim_handle.readline()
            if not bim_line:
                raise base.Refusal(
                    f"{paths.main_bim}: fewer BIM rows than main_v1 PVAR rows"
                )
            chrom_text, pos, variant_id, ref, alt = base.parse_pvar_line(line)
            if base.parse_arm_token(chrom_text) != number:
                raise base.Refusal(
                    f"{paths.main_pvar}: main_v1 chromosome {chrom_text!r} is not arm {number}"
                )
            row_index = n_variants
            n_variants += 1
            index = wanted_by_pos.get(pos)
            if index is None:
                continue
            site = arm_sites[index]
            if ref != site.ref or alt != site.alt:
                continue
            if variant_id != site.ident:
                raise base.Refusal(
                    f"{paths.main_pvar}: matched ID {variant_id!r} != {site.ident}"
                )
            if found[index] is not None:
                raise base.Refusal(
                    f"{arm}: duplicate main_v1 match for {site.ident} "
                    f"{site.ref}/{site.alt}"
                )
            fields = bim_line.split()
            if len(fields) < 6:
                raise base.Refusal(f"{paths.main_bim}: short BIM row at {row_index}")
            try:
                bim_pos = int(fields[3])
            except ValueError as exc:
                raise base.Refusal(
                    f"{paths.main_bim}: non-integer BIM position at row {row_index}"
                ) from exc
            if (
                base.parse_arm_token(fields[0]) != number
                or fields[1] != variant_id
                or bim_pos != pos
            ):
                raise base.Refusal(
                    f"{paths.main_bim}: row {row_index} does not align with main_v1 PVAR"
                )
            a1, a2 = fields[4], fields[5]
            if (
                len(a1) != 1
                or len(a2) != 1
                or frozenset((a1, a2)) != frozenset((site.ref, site.alt))
            ):
                raise base.Refusal(
                    f"{paths.main_bim}: row {row_index} alleles {a1}/{a2} do not match "
                    f"REF/ALT {site.ref}/{site.alt}"
                )
            found[index] = (row_index, a1, a2)
        extra_bim = bim_handle.readline()
        if extra_bim:
            raise base.Refusal(
                f"{paths.main_bim}: more BIM rows than main_v1 PVAR rows"
            )
    if any(item is None for item in found):
        missing_sites = [
            arm_sites[index].ident for index, item in enumerate(found) if item is None
        ]
        raise base.Refusal(
            f"{arm}: usable sites not uniquely matched in main_v1 PVAR/BIM: "
            f"{len(missing_sites)} missing; first={missing_sites[:5]}"
        )
    bytes_per_sample, bed_size = base._validate_bed(paths.main_bed, len(fam))
    expected_bed_size = 3 + n_variants * bytes_per_sample
    if bed_size != expected_bed_size:
        raise base.Refusal(
            f"{arm}: main BED size {bed_size} != 3 + {n_variants}*{bytes_per_sample} "
            f"= {expected_bed_size}"
        )
    sample_index = {sample: index for index, sample in enumerate(fam)}
    added_sample_bytes = np.array(
        [sample_index[sample] // 4 for sample in added_ids], dtype=np.int64
    )
    added_sample_shifts = np.array(
        [2 * (sample_index[sample] % 4) for sample in added_ids], dtype=np.int64
    )
    row_indices = np.array([int(item[0]) for item in found], dtype=np.int64)  # type: ignore[index]
    refs = [site.ref for site in arm_sites]
    alts = [site.alt for site in arm_sites]
    a1_is_ref = np.array(
        [item[1] == arm_sites[index].ref for index, item in enumerate(found)],  # type: ignore[index]
        dtype=bool,
    )
    mapped = [
        MappedSite(
            site=site,
            group_order=group_start + index,
            row_index=int(item[0]),  # type: ignore[index]
            a1=str(item[1]),  # type: ignore[index]
            a2=str(item[2]),  # type: ignore[index]
            a1_is_ref=bool(item[1] == site.ref),  # type: ignore[index]
        )
        for index, site in enumerate(arm_sites)
        for item in (found[index],)
        if item is not None
    ]
    chunk_rows = base.DEFAULT_CHUNK_DECODED_ROWS
    with base.open_bed_rows(paths.main_bed, len(fam), n_variants) as bed_rows:
        for start in range(0, len(arm_sites), chunk_rows):
            stop = min(start + chunk_rows, len(arm_sites))
            rows = bed_rows.rows(row_indices[start:stop])
            _, bases = base.decode_chunk(
                rows,
                refs[start:stop],
                alts[start:stop],
                a1_is_ref[start:stop],
                added_sample_bytes,
                added_sample_shifts,
            )
            sequences[:, group_start + start : group_start + stop] = bases.T
            per_arm_n[:, arm_index] += (bases == base.MISSING).sum(axis=0)
    return mapped


def build_plan(
    run_dir_arg: str | Path,
    main_v1_arg: str | Path | None = None,
    expectations: Expectations | None = None,
) -> DPlan:
    expectations = expectations or DEFAULT_EXPECTATIONS
    run_dir = base.validate_run_dir(run_dir_arg)
    main_v1_dir = _require_directory(
        Path(main_v1_arg or DEFAULT_MAIN_V1), "--main-v1"
    )
    d_dir = _require_directory(run_dir / D_DIR_NAME, f"{D_DIR_NAME} directory")
    samples_dir = _require_directory(d_dir / "samples", f"{D_DIR_NAME}/samples")
    out_dir = d_dir / OUT_DIR_NAME
    _assert_output_absent(out_dir)
    arms = base.SUBGENOME_ARMS[SUBGENOME]
    initial_snapshot = _input_snapshot(run_dir, samples_dir, main_v1_dir, arms)

    ingroup, outgroup, tree = _load_new_lists(samples_dir, expectations)
    old = _verify_old_group(run_dir, main_v1_dir, expectations)
    old_set = frozenset(old.samples)
    ingroup_set = frozenset(ingroup)
    outgroup_set = frozenset(outgroup)
    tree_set = frozenset(tree)
    if not old_set <= ingroup_set:
        missing = sorted(old_set - ingroup_set)[:5]
        raise base.Refusal(
            f"old D tree samples are not all retained in D.ingroup; first={missing}"
        )
    if old_set & outgroup_set:
        raise base.Refusal("old D tree samples moved into the new D.outgroup")
    added_ingroup = ingroup_set - old_set
    added_outgroup = outgroup_set - old_set
    added_ids = tuple(sample for sample in tree if sample not in old_set)
    if len(added_ids) != expectations.added_samples:
        raise base.Refusal(
            f"added sample count {len(added_ids)} != expected {expectations.added_samples}"
        )
    if len(added_ingroup) != expectations.added_ingroup_samples:
        raise base.Refusal(
            f"added ingroup count {len(added_ingroup)} != expected "
            f"{expectations.added_ingroup_samples}"
        )
    if len(added_outgroup) != expectations.added_outgroup_samples:
        raise base.Refusal(
            f"added outgroup count {len(added_outgroup)} != expected "
            f"{expectations.added_outgroup_samples}"
        )
    if len(tree_set) != len(tree):
        raise base.Refusal("D.tree contains duplicates")

    usable_sites, site_counts = _parse_all_sites(run_dir, arms, old)
    if len(usable_sites) != expectations.sites:
        raise base.Refusal(
            f"usable site count {len(usable_sites)} != expected {expectations.sites}"
        )
    site_ident_set = {site.ident for site in usable_sites}
    if len(site_ident_set) != len(usable_sites):
        raise base.Refusal("usable sites contain duplicate IDs")

    total_sites = len(usable_sites)
    sequences = np.empty((len(added_ids), total_sites), dtype=np.uint8)
    per_arm_n = np.zeros((len(added_ids), len(arms)), dtype=np.int64)
    mapped_sites: list[MappedSite] = []
    group_start = 0
    for arm_index, number in enumerate(arms):
        arm = base.arm_name(number)
        arm_sites = [
            site for site in usable_sites if site.arm_number == number
        ]
        mapped = _decode_arm(
            run_dir,
            main_v1_dir,
            number,
            arm_index,
            group_start,
            total_sites,
            arm_sites,
            tree_set,
            added_ids,
            sequences,
            per_arm_n,
        )
        if len(mapped) != site_counts[arm]:
            raise base.Refusal(f"{arm}: decoded site count mismatch")
        mapped_sites.extend(mapped)
        group_start += site_counts[arm]
    if group_start != total_sites:
        raise base.Refusal("site group offsets do not reach total site count")
    if [mapped.group_order for mapped in mapped_sites] != list(range(total_sites)):
        raise base.Refusal("site mappings are not in frozen group site order")
    added_total_n = per_arm_n.sum(axis=1)
    all_n = [
        sample for sample, count in zip(added_ids, added_total_n) if int(count) == total_sites
    ]
    if all_n:
        raise base.Refusal(f"all-N added D tree samples: {all_n[:5]}")
    total_n_by_sample: dict[str, int] = dict(zip(old.samples, old.n_n))
    for sample, count in zip(added_ids, added_total_n):
        total_n_by_sample[sample] = int(count)
    for sample in tree:
        n_n = total_n_by_sample[sample]
        if n_n < 0 or n_n > total_sites:
            raise base.Refusal(f"invalid N count for sample {sample}")
        if n_n == total_sites:
            raise base.Refusal(f"all-N D tree sample: {sample}")

    _assert_snapshot_stable(initial_snapshot, run_dir, samples_dir, main_v1_dir, arms)
    return DPlan(
        run_dir=run_dir,
        d_dir=d_dir,
        samples_dir=samples_dir,
        out_dir=out_dir,
        main_v1_dir=main_v1_dir,
        arms=arms,
        expectations=expectations,
        ingroup=ingroup,
        outgroup=outgroup,
        tree=tree,
        old=old,
        old_group_done=old.group_done,
        initial_snapshot=initial_snapshot,
        added_ids=added_ids,
        added_sequences=sequences,
        added_per_arm_n=per_arm_n,
        total_n_by_sample=total_n_by_sample,
        mapped_sites=mapped_sites,
        site_counts_by_arm=site_counts,
        site_list_bytes=old.site_list_bytes,
        script_sha256=base.sha256_file(Path(__file__)),
    )


def _write_fasta(path: Path, plan: DPlan) -> int:
    total_sites = len(plan.mapped_sites)
    tree = plan.tree
    old_index = {sample: plan.old.seq_offsets[sample] for sample in plan.old.samples}
    added_index = {sample: index for index, sample in enumerate(plan.added_ids)}
    total = 0
    for sample in tree:
        header = f">{sample}\n".encode("utf-8")
        if sample in old_index:
            total += len(header) + total_sites + 1
        else:
            if sample not in added_index:
                raise base.Refusal(f"sample {sample} is neither old nor added")
            total += len(header) + total_sites + 1
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
    try:
        os.ftruncate(fd, total)
        offset = 0
        with (plan.run_dir / OUT_DIR_NAME / "by_group" / SUBGENOME / "D.4dtv.fa").open(
            "rb"
        ) as old_handle:
            for sample in tree:
                header = f">{sample}\n".encode("utf-8")
                if sample in old_index:
                    old_handle.seek(old_index[sample])
                    sequence = old_handle.read(total_sites)
                    if len(sequence) != total_sites:
                        raise base.Refusal(f"short old FASTA read for {sample}")
                else:
                    sequence = plan.added_sequences[added_index[sample]].tobytes()
                base._pwrite_all(fd, header, offset, label=f"{path} header {sample}")
                offset += len(header)
                base._pwrite_all(
                    fd,
                    sequence + b"\n",
                    offset,
                    label=f"{path} sequence {sample}",
                )
                offset += total_sites + 1
        if offset != total:
            raise base.Refusal(f"{path}: FASTA write ended at {offset}, expected {total}")
        os.fsync(fd)
    finally:
        os.close(fd)
    return total


def _write_plan(plan: DPlan) -> dict:
    _assert_output_absent(plan.out_dir)
    base._ensure_dir(plan.out_dir)
    out_dir = plan.out_dir
    new_tree_count = len(plan.tree)
    total_sites = len(plan.mapped_sites)
    old_set = frozenset(plan.old.samples)
    ingroup_set = frozenset(plan.ingroup)
    outgroup_set = frozenset(plan.outgroup)
    old_order_by_sample = {sample: index for index, sample in enumerate(plan.old.samples)}
    n_by_sample = plan.total_n_by_sample
    all_n_count = sum(1 for count in n_by_sample.values() if count == total_sites)
    added_ingroup_count = len(ingroup_set - old_set)
    added_outgroup_count = len(outgroup_set - old_set)

    fasta_path = out_dir / "D.4dtv.fa"
    _write_fasta(fasta_path, plan)
    base._write_exclusive(
        out_dir / "D.4dtv.sites.txt", plan.site_list_bytes.decode("ascii")
    )

    site_rows = []
    for order, mapped in enumerate(plan.mapped_sites):
        site = mapped.site
        site_rows.append(
            {
                "site_order": order,
                "arm": site.arm,
                "sites_tsv_row": site.sites_tsv_row,
                "arm_site_order": site.arm_site_order,
                "main_bim_row": mapped.row_index,
                "id": site.ident,
                "chrom": site.arm_number,
                "pos": site.pos,
                "ref": site.ref,
                "alt": site.alt,
                "a1": mapped.a1,
                "a2": mapped.a2,
                "a1_is_ref": int(mapped.a1_is_ref),
            }
        )
    base._write_tsv_rows(out_dir / "D.site_audit.tsv", SITE_AUDIT_COLUMNS, site_rows)

    sample_rows = []
    for order, sample in enumerate(plan.tree):
        n_n = n_by_sample[sample]
        sample_rows.append(
            {
                "subgenome": SUBGENOME,
                "order": order,
                "sample": sample,
                "role": "outgroup" if sample in outgroup_set else "ingroup",
                "old_tree_member": int(sample in old_set),
                "n_sites": total_sites,
                "n_N": n_n,
                "n_acgt": total_sites - n_n,
                "all_N": int(n_n == total_sites),
            }
        )
    base._write_tsv_rows(out_dir / "D.sample_audit.tsv", SAMPLE_AUDIT_COLUMNS, sample_rows)

    added_index = {sample: index for index, sample in enumerate(plan.added_ids)}
    new_tip_rows = []
    for order, sample in enumerate(plan.tree):
        if sample not in added_index:
            continue
        n_n = n_by_sample[sample]
        row = {
            "new_order": order,
            "sample": sample,
            "role": "outgroup" if sample in outgroup_set else "ingroup",
            "n_sites": total_sites,
            "n_N": n_n,
            "n_acgt": total_sites - n_n,
            "all_N": int(n_n == total_sites),
        }
        added_row = added_index[sample]
        for arm_index, number in enumerate(plan.arms):
            row[f"{base.arm_name(number)}_n_N"] = int(
                plan.added_per_arm_n[added_row, arm_index]
            )
        new_tip_rows.append(row)
    base._write_tsv_rows(out_dir / "D.new_tip_GT_audit.tsv", NEW_TIP_COLUMNS, new_tip_rows)

    fasta_check = base._verify_final_fasta(
        fasta_path,
        plan.tree,
        total_sites,
        [n_by_sample[sample] for sample in plan.tree],
        label=str(fasta_path),
    )
    _, new_shas = _fasta_index(fasta_path, plan.tree, total_sites)
    old_identity_rows = []
    for order, sample in enumerate(plan.tree):
        if sample not in old_set:
            continue
        old_sha = plan.old.seq_shas[sample]
        new_sha = new_shas[sample]
        if old_sha != new_sha:
            raise base.Refusal(
                f"old sample {sample} sequence changed in new FASTA: "
                f"{old_sha} != {new_sha}"
            )
        old_identity_rows.append(
            {
                "new_order": order,
                "sample": sample,
                "old_order": old_order_by_sample[sample],
                "old_sha256": old_sha,
                "new_sha256": new_sha,
                "n_sites": total_sites,
                "n_N": n_by_sample[sample],
                "identical": 1,
            }
        )
    if len(old_identity_rows) != plan.expectations.old_tree_samples:
        raise base.Refusal(
            f"old identity rows {len(old_identity_rows)} != {plan.expectations.old_tree_samples}"
        )
    base._write_tsv_rows(
        out_dir / "D.shared_GT_identity.tsv",
        SHARED_IDENTITY_COLUMNS,
        old_identity_rows,
    )

    checks = [
        {
            "check": "old_group_frozen",
            "observed": True,
            "expected": True,
            "ok": True,
            "detail": "all old D group outputs verified against old done.json",
        },
        {
            "check": "old_arm_inputs_frozen",
            "observed": len(plan.arms),
            "expected": len(base.SUBGENOME_ARMS[SUBGENOME]),
            "ok": len(plan.arms) == len(base.SUBGENOME_ARMS[SUBGENOME]),
            "detail": "current main_v1/final input fingerprints match all 14 arm done.json files",
        },
        {
            "check": "old_sample_count",
            "observed": len(plan.old.samples),
            "expected": plan.expectations.old_tree_samples,
            "ok": len(plan.old.samples) == plan.expectations.old_tree_samples,
            "detail": "old 5270 D tree samples retained",
        },
        {
            "check": "old_core_samples",
            "observed": plan.old_group_done.get("core_samples"),
            "expected": plan.expectations.old_core_samples,
            "ok": plan.old_group_done.get("core_samples")
            == plan.expectations.old_core_samples,
            "detail": "unchanged old 5036 core samples remain in D.ingroup",
        },
        {
            "check": "old_outgroup_samples",
            "observed": plan.old_group_done.get("outgroup_samples"),
            "expected": plan.expectations.old_outgroup_samples,
            "ok": plan.old_group_done.get("outgroup_samples")
            == plan.expectations.old_outgroup_samples,
            "detail": "old 234 L2 outgroup samples are now D ingroup",
        },
        {
            "check": "new_ingroup_samples",
            "observed": len(plan.ingroup),
            "expected": plan.expectations.ingroup_samples,
            "ok": len(plan.ingroup) == plan.expectations.ingroup_samples,
            "detail": "corrected D ingroup list",
        },
        {
            "check": "new_outgroup_samples",
            "observed": len(plan.outgroup),
            "expected": plan.expectations.outgroup_samples,
            "ok": len(plan.outgroup) == plan.expectations.outgroup_samples,
            "detail": "corrected D outgroup list",
        },
        {
            "check": "new_tree_samples",
            "observed": len(plan.tree),
            "expected": plan.expectations.tree_samples,
            "ok": len(plan.tree) == plan.expectations.tree_samples,
            "detail": "corrected D tree list",
        },
        {
            "check": "new_tree_equals_union",
            "observed": True,
            "expected": True,
            "ok": set(plan.tree) == set(plan.ingroup) | set(plan.outgroup),
            "detail": "D.tree is exactly D.ingroup union D.outgroup",
        },
        {
            "check": "added_samples",
            "observed": len(plan.added_ids),
            "expected": plan.expectations.added_samples,
            "ok": len(plan.added_ids) == plan.expectations.added_samples,
            "detail": "old 5270 plus 364 added samples",
        },
        {
            "check": "added_ingroup_samples",
            "observed": added_ingroup_count,
            "expected": plan.expectations.added_ingroup_samples,
            "ok": added_ingroup_count == plan.expectations.added_ingroup_samples,
            "detail": "the four L1/L2 mixed records and L3 are D ingroup",
        },
        {
            "check": "added_outgroup_samples",
            "observed": added_outgroup_count,
            "expected": plan.expectations.added_outgroup_samples,
            "ok": added_outgroup_count == plan.expectations.added_outgroup_samples,
            "detail": "359 pure-L1 family records are D outgroup",
        },
        {
            "check": "usable_sites",
            "observed": total_sites,
            "expected": plan.expectations.sites,
            "ok": total_sites == plan.expectations.sites,
            "detail": "frozen old site count",
        },
        {
            "check": "site_row_index_verified",
            "observed": total_sites,
            "expected": plan.expectations.sites,
            "ok": total_sites == plan.expectations.sites,
            "detail": "all usable sites matched exactly in main_v1 PVAR/BIM/BED",
        },
        {
            "check": "all_N_leaves",
            "observed": all_n_count,
            "expected": 0,
            "ok": all_n_count == 0,
            "detail": "no all-N leaf in the new D tree",
        },
        {
            "check": "old_sequence_identity",
            "observed": len(old_identity_rows),
            "expected": plan.expectations.old_tree_samples,
            "ok": len(old_identity_rows) == plan.expectations.old_tree_samples,
            "detail": "per-ID old sequence SHA-256 matches new FASTA",
        },
        {
            "check": "output_fasta_records",
            "observed": fasta_check["records"],
            "expected": new_tree_count,
            "ok": fasta_check["records"] == new_tree_count,
            "detail": "new D.4dtv.fa record count",
        },
        {
            "check": "output_fasta_length",
            "observed": fasta_check["bytes"],
            "expected": sum(
                len(f">{sample}\n".encode("utf-8")) + total_sites + 1
                for sample in plan.tree
            ),
            "ok": fasta_check["bytes"]
            == sum(
                len(f">{sample}\n".encode("utf-8")) + total_sites + 1
                for sample in plan.tree
            ),
            "detail": "new D.4dtv.fa byte length",
        },
        {
            "check": "output_fasta_acgtn",
            "observed": "ACGTN",
            "expected": "ACGTN",
            "ok": fasta_check["acgtn_check"] is True,
            "detail": "final D.4dtv.fa bases are ACGTN only",
        },
        {
            "check": "input_fingerprints_stable",
            "observed": True,
            "expected": True,
            "ok": True,
            "detail": "all sampled input fingerprints unchanged",
        },
    ]
    failed_checks = [item["check"] for item in checks if not item["ok"]]
    if failed_checks:
        raise base.Refusal(
            "one or more D matrix checks failed: " + ", ".join(failed_checks)
        )
    base._write_tsv_rows(out_dir / "D.checks.tsv", base.CHECK_COLUMNS, checks)

    summary = {
        "schema": SUMMARY_SCHEMA,
        "subgenome": SUBGENOME,
        "arms": [base.arm_name(number) for number in plan.arms],
        "sites_by_arm": {
            base.arm_name(number): plan.site_counts_by_arm[base.arm_name(number)]
            for number in plan.arms
        },
        "usable_sites": total_sites,
        "tree_samples": len(plan.tree),
        "ingroup_samples": len(plan.ingroup),
        "outgroup_samples": len(plan.outgroup),
        "old_tree_samples": len(plan.old.samples),
        "old_core_samples": plan.old_group_done.get("core_samples"),
        "old_outgroup_samples": plan.old_group_done.get("outgroup_samples"),
        "added_samples": len(plan.added_ids),
        "all_N_leaves": [],
        "old_group_done_sha256": base.sha256_file(
            plan.run_dir / OUT_DIR_NAME / "by_group" / SUBGENOME / "done.json"
        ),
        "old_group_fasta_sha256": plan.old.fasta_sha256,
        "old_group_sites_sha256": plan.old.site_list_sha256,
        "site_row_mapping": "sites_tsv_row=1-based data row; site_order/arm_site_order/main_bim_row=0-based; verified main_v1 PVAR/BIM row alignment",
        "checks": checks,
    }
    base._write_json_exclusive(out_dir / "D.summary.json", summary)

    _assert_snapshot_stable(
        plan.initial_snapshot,
        plan.run_dir,
        plan.samples_dir,
        plan.main_v1_dir,
        plan.arms,
    )
    outputs = {}
    for name in OUTPUT_FILES:
        target = out_dir / name
        if not target.is_file():
            raise base.Refusal(f"missing output after writing: {target}")
        outputs[name] = {
            "bytes": target.stat().st_size,
            "sha256": base.sha256_file(target),
        }
    done = {
        "schema": DONE_SCHEMA,
        "status": "complete",
        "subgenome": SUBGENOME,
        "script_sha256": plan.script_sha256,
        "old_script_sha256": base.sha256_file(Path(base.__file__)),
        "counts": {
            "tree_samples": len(plan.tree),
            "ingroup_samples": len(plan.ingroup),
            "outgroup_samples": len(plan.outgroup),
            "old_tree_samples": len(plan.old.samples),
            "old_core_samples": plan.old_group_done.get("core_samples"),
            "old_outgroup_samples": plan.old_group_done.get("outgroup_samples"),
            "added_samples": len(plan.added_ids),
            "added_ingroup_samples": added_ingroup_count,
            "added_outgroup_samples": added_outgroup_count,
            "usable_sites": total_sites,
        },
        "outputs": outputs,
        "checks": checks,
        "input_fingerprints": plan.initial_snapshot,
        "old_group": {
            "done_sha256": base.sha256_file(
                plan.run_dir / OUT_DIR_NAME / "by_group" / SUBGENOME / "done.json"
            ),
            "fa_sha256": plan.old.fasta_sha256,
            "sites_sha256": plan.old.site_list_sha256,
            "tree_samples": len(plan.old.samples),
            "core_samples": plan.old_group_done.get("core_samples"),
            "outgroup_samples": plan.old_group_done.get("outgroup_samples"),
            "usable_sites": plan.old_group_done.get("usable_sites"),
        },
    }
    base._write_json_exclusive(out_dir / "done.json", done)
    return done


def _preflight_report(plan: DPlan) -> dict:
    return {
        "schema": DONE_SCHEMA,
        "stage": "preflight",
        "status": "preflight_ok",
        "subgenome": SUBGENOME,
        "run_dir": str(plan.run_dir),
        "d_dir": str(plan.d_dir),
        "output_dir": str(plan.out_dir),
        "counts": {
            "tree_samples": len(plan.tree),
            "ingroup_samples": len(plan.ingroup),
            "outgroup_samples": len(plan.outgroup),
            "old_tree_samples": len(plan.old.samples),
            "added_samples": len(plan.added_ids),
            "usable_sites": len(plan.mapped_sites),
        },
        "old_group": {
            "done_sha256": base.sha256_file(
                plan.run_dir / OUT_DIR_NAME / "by_group" / SUBGENOME / "done.json"
            ),
            "fa_sha256": plan.old.fasta_sha256,
            "sites_sha256": plan.old.site_list_sha256,
        },
        "outputs": list(OUTPUT_FILES),
    }


def run_stage(
    run_dir: str | Path,
    main_v1_dir: str | Path | None = None,
    *,
    execute: bool = False,
    expectations: Expectations | None = None,
) -> dict:
    plan = build_plan(run_dir, main_v1_dir, expectations)
    if not execute:
        return _preflight_report(plan)
    done = _write_plan(plan)
    return {
        "schema": DONE_SCHEMA,
        "stage": "execute",
        "status": "complete",
        "subgenome": SUBGENOME,
        "output_dir": str(plan.out_dir),
        "counts": done["counts"],
        "outputs": done["outputs"],
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", required=True, help="Absolute NNrun_v1_phylo directory")
    parser.add_argument(
        "--main-v1",
        default=str(DEFAULT_MAIN_V1),
        help="Absolute main_v1 PLINK directory",
    )
    parser.add_argument(
        "--stage",
        choices=("preflight", "execute"),
        default="preflight",
        help="Read-only preflight (default) or explicit output execution",
    )
    args = parser.parse_args(argv)
    try:
        report = run_stage(
            args.run_dir,
            args.main_v1,
            execute=args.stage == "execute",
        )
    except (base.Refusal, ValueError, OSError, json.JSONDecodeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(report, indent=2, sort_keys=True, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    os.nice(19)
    raise SystemExit(main())
