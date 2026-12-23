#!/usr/bin/env python3
"""Compute the frozen 20-cell training grid and pool five training windows.

This module is deliberately training-only: it opens frozen manifests and the
cohort mask files, but never opens chr6/chr7 masks, protected genotypes, or the
source VCF/PGEN/BED files.  Mask summaries bind the untouched source hashes;
the frozen plan, map-plan and keep files are re-hashed here.  The vectorized
coarse surface is the frozen ``predictive_grid_math`` implementation; this
entry does not replace the separate official-corner validation required before
a real full-grid launch.
"""

import argparse
import json
import math
import sys
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from cp_likelihood_toy import RUN
from inventory import sha256
from predictive_grid_math import CELLS, MU, NE, forward_grid, pooled

ROOT = RUN / "cp/predictive_v1"
FREEZE = ROOT / "freeze.json"
EXPORT = ROOT / "training_export_v1.json"
KEEP = ROOT / "training45.keep"
MAP_PLAN = RUN.parent / "51run_finescale_ibd_multichrom/map_window_plan_v2.json"
V4_PLAN = RUN / "inputs/cp45_execution_plan_v4.json"
EXTEND_ROOT = RUN / "cp/predictive_extend_v1"
GRID_ROOT = RUN / "cp/predictive_grid_v1"

FREEZE_HASH = "974e9e8a1706fe5876d4721d2fdcb0a180121999048afe5d0fb7af8bf3ddf948"
EXPORT_HASH = "a1264ec2b9b2e51f96cb29ba8b511593f6d935eda5a2c576c7a3e9d21db34220"
KEEP_HASH = "5cda447548f258946e8c24488fbf6709e24c39916e42df72accd8045bbab8d02"
MAP_PLAN_HASH = "b590e1512033290b8715d29057b3f2e9688c307b3d5d18415f5d3744af4b997d"
V4_PLAN_HASH = "db8913a53bb1cda3164072d591e6b6737a27e1de122ee8739f79fcc3b96fea88"

COHORTS = ("lr24", "cl8", "joint16", "lr23_transfer")
SUBGENOMES = ("A", "B", "D")

LIMITS = (
    "Training-only 20-cell coarse likelihood entry. It abstains from pooling "
    "a recipient unless that recipient is eligible in all five windows and "
    "never reads chr6/chr7 or protected genotypes. Source genotype hashes are "
    "carried from each hash-verified mask summary; raw source files are not "
    "reopened. Selection remains subject to the frozen leave-out and "
    "official-corner validation gates."
)


class Refusal(ValueError):
    """A frozen input or mask failed a required integrity gate."""


class MissingWindows(Refusal):
    """One or more of the five frozen training windows are absent."""

    def __init__(self, missing):
        self.missing = tuple(missing)
        super().__init__("Missing required training windows: " + ", ".join(self.missing))


@dataclass(frozen=True)
class CohortSpec:
    name: str
    donors: tuple[str, ...]
    tune: tuple[str, ...]
    classes: Mapping[str, str] | None = None


@dataclass(frozen=True)
class Contract:
    cohorts: Mapping[str, CohortSpec]
    subgenomes: Mapping[str, tuple[str, ...]]
    training_ids: frozenset[str]
    manifest_sha256: Mapping[str, str]


@dataclass(frozen=True)
class MaskRoots:
    frozen: Path = ROOT
    extension: Path = EXTEND_ROOT


@dataclass(frozen=True)
class WindowMask:
    cohort: str
    chromosome: str
    directory: Path
    summary_sha256: str
    manifest_sha256: Mapping[str, str]
    input_sha256: Mapping[str, str]
    artifact_sha256: Mapping[str, str]
    markers: int
    donors: tuple[str, ...]
    recipients: tuple[str, ...]
    ineligible: tuple[str, ...]
    calls: tuple[int, ...]
    positions: tuple[int, ...]
    rates: tuple[float, ...]
    donor_sequences: tuple[str, ...]
    recipient_sequences: tuple[str, ...]


def _is_sha(value):
    return (
        isinstance(value, str)
        and len(value) == 64
        and all(char in "0123456789abcdef" for char in value)
    )


def _read_json(path):
    path = Path(path)
    try:
        return json.loads(path.read_text())
    except FileNotFoundError as exc:
        raise Refusal(f"Missing required file: {path}") from exc
    except (json.JSONDecodeError, UnicodeDecodeError) as exc:
        raise Refusal(f"Invalid JSON: {path}") from exc


def _check_frozen_hash(path, expected, label):
    try:
        actual = sha256(Path(path))
    except FileNotFoundError as exc:
        raise Refusal(f"Missing frozen {label}: {path}") from exc
    if actual != expected:
        raise Refusal(f"Changed frozen {label}: {path}")
    return actual


def load_contract():
    """Load and validate the frozen training roster and five-window design."""
    _check_frozen_hash(FREEZE, FREEZE_HASH, "freeze manifest")
    _check_frozen_hash(EXPORT, EXPORT_HASH, "training export")
    _check_frozen_hash(KEEP, KEEP_HASH, "training keep")
    _check_frozen_hash(MAP_PLAN, MAP_PLAN_HASH, "map plan")
    _check_frozen_hash(V4_PLAN, V4_PLAN_HASH, "v4 extraction plan")

    freeze = _read_json(FREEZE)
    export = _read_json(EXPORT)
    keep_lines = KEEP.read_text().splitlines()
    if not keep_lines or keep_lines[0] != "#IID":
        raise Refusal("Bad training45 keep header")
    roster = keep_lines[1:]
    if len(roster) != 45 or len(set(roster)) != 45 or any(not item for item in roster):
        raise Refusal("Training45 keep file must contain 45 unique IDs")
    if sha256(KEEP) != KEEP_HASH:
        raise Refusal("Changed training45 keep file")

    permitted = export.get("training_ids_ordered")
    if (
        not isinstance(permitted, list)
        or len(permitted) != 45
        or len(set(permitted)) != 45
        or roster != permitted
    ):
        raise Refusal("Training roster and keep file differ")
    if export.get("freeze_sha256") != FREEZE_HASH:
        raise Refusal("Training export points at another freeze")
    if export.get("keep_sha256") != KEEP_HASH:
        raise Refusal("Training export points at another keep file")
    if export.get("map_plan_sha256") != MAP_PLAN_HASH:
        raise Refusal("Training export points at another map plan")

    if freeze.get("seed") != 20261219:
        raise Refusal("Unexpected frozen seed")
    if freeze.get("ordering") != "sha256(20261219:IID), byte lexical":
        raise Refusal("Unexpected frozen ordering")
    coarse = freeze.get("coarse_grid")
    if not isinstance(coarse, dict):
        raise Refusal("Missing frozen coarse grid")
    try:
        ne = tuple(float(value) for value in coarse.get("Ne", ()))
        mu = tuple(float(value) for value in coarse.get("mutation", ()))
    except (TypeError, ValueError) as exc:
        raise Refusal("Malformed frozen coarse grid") from exc
    if ne != tuple(NE) or mu != tuple(MU):
        raise Refusal("Frozen coarse grid differs from predictive_grid_math")

    chromosomes = freeze.get("chromosomes")
    if not isinstance(chromosomes, dict) or set(chromosomes) != set(SUBGENOMES):
        raise Refusal("Frozen chromosome map must contain A/B/D")
    subgenomes = {}
    tune_windows = set()
    for sg in SUBGENOMES:
        block = chromosomes.get(sg)
        if not isinstance(block, dict):
            raise Refusal(f"Missing frozen chromosome block for {sg}")
        tune = block.get("tune")
        expected = [f"chr{number}{sg}" for number in range(1, 6)]
        if not isinstance(tune, list) or tune != expected or len(set(tune)) != 5:
            raise Refusal(f"Frozen tuning windows for {sg} are not chr1-5")
        subgenomes[sg] = tuple(tune)
        tune_windows.update(tune)

    prohibited = export.get("prohibited_chromosomes")
    expected_prohibited = {f"chr{number}{sg}" for sg in SUBGENOMES for number in (6, 7)}
    if not isinstance(prohibited, list) or set(prohibited) != expected_prohibited:
        raise Refusal("Training export must prohibit chr6/chr7 only")
    if tune_windows & set(prohibited):
        raise Refusal("Prohibited chromosome in tuning windows")

    windows = export.get("windows")
    if not isinstance(windows, list) or len(windows) != 15:
        raise Refusal("Training export must contain 15 windows")
    window_chromosomes = [
        item.get("chromosome") if isinstance(item, dict) else None for item in windows
    ]
    if len(set(window_chromosomes)) != 15 or set(window_chromosomes) != tune_windows:
        raise Refusal("Training export windows differ from the frozen design")

    cohort_data = freeze.get("cohorts")
    if not isinstance(cohort_data, dict) or set(cohort_data) != set(COHORTS):
        raise Refusal("Frozen cohorts must be the four training cohorts")
    allowed = frozenset(permitted)
    cohorts = {}
    for name in COHORTS:
        raw = cohort_data.get(name)
        if not isinstance(raw, dict):
            raise Refusal(f"Missing frozen cohort {name}")
        donors = raw.get("donors")
        tune = raw.get("tune")
        if (
            not isinstance(donors, list)
            or not isinstance(tune, list)
            or not donors
            or not tune
            or len(set(donors)) != len(donors)
            or len(set(tune)) != len(tune)
            or set(donors) & set(tune)
        ):
            raise Refusal(f"Malformed donor/tune split for {name}")
        if not set(donors + tune) <= allowed:
            raise Refusal(f"Nontraining ID in frozen cohort {name}")
        cohorts[name] = (tuple(donors), tuple(tune))

    lr_tune = set(cohorts["lr24"][1])
    cl_tune = set(cohorts["cl8"][1])
    specs = {}
    for name in COHORTS:
        donors, tune = cohorts[name]
        classes = None
        if name == "joint16":
            classes = {}
            for iid in tune:
                in_lr = iid in lr_tune
                in_cl = iid in cl_tune
                if in_lr == in_cl:
                    raise Refusal("Joint recipient is not uniquely LR or CL")
                classes[iid] = "LR" if in_lr else "CL"
            if set(classes.values()) != {"CL", "LR"}:
                raise Refusal("Joint cohort must contain LR and CL recipients")
        specs[name] = CohortSpec(name, donors, tune, classes or None)

    manifest = {
        "freeze": FREEZE_HASH,
        "export": EXPORT_HASH,
        "keep": KEEP_HASH,
        "map_plan": MAP_PLAN_HASH,
        "v4_plan": V4_PLAN_HASH,
    }
    return Contract(specs, subgenomes, allowed, manifest)


def mask_directory(chromosome, contract, roots=None):
    """Return the frozen or extension mask directory for a permitted window."""
    if not isinstance(chromosome, str) or len(chromosome) != 5:
        raise Refusal(f"Malformed chromosome: {chromosome!r}")
    sg = chromosome[-1]
    if sg not in SUBGENOMES:
        raise Refusal(f"Unknown subgenome: {chromosome}")
    if chromosome not in contract.subgenomes.get(sg, ()):
        raise Refusal(f"Not a frozen tuning window: {chromosome}")
    roots = MaskRoots() if roots is None else roots
    if chromosome[3] == "1":
        base = Path(roots.frozen)
    elif chromosome[3] in "2345":
        base = Path(roots.extension)
    else:
        raise Refusal(f"Chromosome outside the five training windows: {chromosome}")
    return base / f"training_{chromosome}"


def _bind_input_hashes(summary, chromosome, contract):
    raw = summary.get("input_sha256")
    if not isinstance(raw, dict) or not raw:
        raise Refusal("Mask summary has no input_sha256")
    inputs = {}
    for path, digest in raw.items():
        if not isinstance(path, str) or not _is_sha(digest):
            raise Refusal("Malformed input_sha256 in mask summary")
        inputs[path] = digest
    by_name = {Path(path).name: digest for path, digest in inputs.items()}
    required = {"map_window_plan_v2.json": contract.manifest_sha256["map_plan"]}
    if chromosome[3] in "2345":
        required.update(
            {
                "cp45_execution_plan_v4.json": contract.manifest_sha256["v4_plan"],
                "training45.keep": contract.manifest_sha256["keep"],
            }
        )
    for name, expected in required.items():
        if by_name.get(name) != expected:
            raise Refusal(f"Mask input hash is not bound to frozen {name}")
    return inputs


def _read_callability(path, spec):
    lines = path.read_text().splitlines()
    if not lines or lines[0] != "sample\tobserved\ttotal\teligible":
        raise Refusal(f"Bad callability header: {path}")
    rows = []
    for line in lines[1:]:
        fields = line.split("\t")
        if len(fields) != 4:
            raise Refusal(f"Malformed callability row: {path}")
        sample, observed_text, total_text, eligible_text = fields
        try:
            observed = int(observed_text)
            total = int(total_text)
        except ValueError as exc:
            raise Refusal(f"Non-integer callability count: {path}") from exc
        if eligible_text not in ("true", "false"):
            raise Refusal(f"Bad callability flag: {path}")
        if observed < 0 or total <= 0 or observed > total:
            raise Refusal(f"Invalid callability count: {path}")
        eligible = observed * 2 >= total
        if (eligible_text == "true") != eligible:
            raise Refusal(f"Callability flag disagrees with counts: {path}")
        rows.append((sample, observed, total, eligible))
    if [row[0] for row in rows] != list(spec.tune):
        raise Refusal(f"Callability sample order differs for {spec.name}")
    totals = {row[2] for row in rows}
    if len(totals) != 1:
        raise Refusal(f"Callability totals disagree: {path}")
    return rows


def _read_phase(path, names, donors, recipients, sites, eligible_names, call_rows):
    lines = path.read_text().splitlines()
    if len(lines) < 3:
        raise Refusal(f"Malformed phase header: {path}")
    try:
        count = int(lines[0])
        count_sites = int(lines[1])
    except ValueError as exc:
        raise Refusal(f"Non-integer phase counts: {path}") from exc
    if not lines[2].startswith("P ") or count != len(names) or count_sites != sites:
        raise Refusal(f"Phase identity mismatch: {path}")
    try:
        positions = tuple(int(value) for value in lines[2].split()[1:])
    except ValueError as exc:
        raise Refusal(f"Non-integer phase positions: {path}") from exc
    if len(positions) != sites or len(set(positions)) != sites:
        raise Refusal(f"Phase position count mismatch: {path}")
    if any(right <= left for left, right in zip(positions, positions[1:])):
        raise Refusal(f"Phase positions are not strictly increasing: {path}")
    sequences = lines[3:]
    if len(sequences) != count or any(len(sequence) != sites for sequence in sequences):
        raise Refusal(f"Phase sequence shape mismatch: {path}")
    if any(set(sequence) - set("01") for sequence in sequences[: len(donors)]):
        raise Refusal(f"Incomplete donor haplotype: {path}")
    if any(set(sequence) - set("019") for sequence in sequences):
        raise Refusal(f"Invalid recipient haplotype: {path}")

    call_by_sample = {row[0]: row for row in call_rows}
    for iid, sequence in zip(recipients, sequences[len(donors) :]):
        observed = sites - sequence.count("9")
        if iid not in eligible_names or call_by_sample[iid][1] != observed:
            raise Refusal(f"Phase observed count differs for {iid}")
        if call_by_sample[iid][3] is not True:
            raise Refusal(f"Phase contains an ineligible recipient: {iid}")
    return positions, sequences


def load_window_mask(cohort, chromosome, contract, roots=None):
    """Validate and load one training-only window mask for one cohort."""
    spec = contract.cohorts.get(cohort)
    if spec is None:
        raise Refusal(f"Unknown frozen cohort: {cohort}")
    if not set(spec.donors + spec.tune) <= set(contract.training_ids):
        raise Refusal(f"Cohort {cohort} contains a nontraining ID")
    if set(spec.donors) & set(spec.tune):
        raise Refusal(f"Cohort {cohort} has overlapping donors and recipients")

    directory = mask_directory(chromosome, contract, roots)
    summary_path = directory / "summary.json"
    if not summary_path.is_file():
        raise Refusal(f"Mask summary is missing: {summary_path}")
    summary = _read_json(summary_path)
    if summary.get("chromosome") != chromosome:
        raise Refusal(f"Mask chromosome does not match {chromosome}")
    if summary.get("freeze_sha256") != contract.manifest_sha256["freeze"]:
        raise Refusal(f"Mask freeze hash mismatch: {summary_path}")
    if summary.get("export_sha256") != contract.manifest_sha256["export"]:
        raise Refusal(f"Mask export hash mismatch: {summary_path}")
    inputs = _bind_input_hashes(summary, chromosome, contract)

    cohort_summaries = summary.get("cohorts")
    if not isinstance(cohort_summaries, dict):
        raise Refusal(f"Mask summary has no cohort block: {summary_path}")
    basis = cohort_summaries.get(cohort)
    if not isinstance(basis, dict) or basis.get("gate_pass") is not True:
        raise Refusal(f"Mask gate failed for {cohort}/{chromosome}")
    outputs = basis.get("output_sha256")
    required_names = {
        f"{cohort}.markers.tsv",
        f"{cohort}.callability.tsv",
        f"{cohort}.phase",
        f"{cohort}.ids",
        f"{cohort}.rec",
        f"{cohort}.donors",
    }
    if not isinstance(outputs, dict) or {
        Path(path).name for path in outputs
    } != required_names:
        raise Refusal(f"Mask artifact set differs for {cohort}/{chromosome}")
    for path_text, digest in outputs.items():
        if not isinstance(path_text, str) or not _is_sha(digest):
            raise Refusal(f"Malformed output_sha256 for {cohort}/{chromosome}")
        path = Path(path_text)
        if (
            path.is_symlink()
            or path.resolve() != path
            or path.parent != directory
            or not path.is_file()
            or sha256(path) != digest
        ):
            raise Refusal(f"Mask artifact hash/placement mismatch: {path}")

    call_rows = _read_callability(directory / f"{cohort}.callability.tsv", spec)
    sites = call_rows[0][2]
    if sites < 100:
        raise Refusal(f"Mask has fewer than 100 retained markers: {cohort}/{chromosome}")
    if basis.get("tune_total") != len(call_rows) or basis.get("tune_eligible") != sum(
        row[3] for row in call_rows
    ):
        raise Refusal(f"Mask tune counts disagree with callability: {cohort}/{chromosome}")
    counts = basis.get("counts")
    if isinstance(counts, dict) and counts.get("retained") is not None:
        if counts["retained"] != sites:
            raise Refusal(f"Mask retained count disagrees: {cohort}/{chromosome}")

    eligible_names = [row[0] for row in call_rows if row[3]]
    expected_names = list(spec.donors) + eligible_names
    ineligible = [row[0] for row in call_rows if not row[3]]
    if not set(expected_names) <= set(contract.training_ids):
        raise Refusal(f"Mask contains a nontraining ID: {cohort}/{chromosome}")

    ids_lines = (directory / f"{cohort}.ids").read_text().splitlines()
    names = []
    for line in ids_lines:
        fields = line.split("\t")
        if len(fields) != 3 or fields[0] != fields[1] or fields[2] != "1":
            raise Refusal(f"Malformed ids row: {cohort}/{chromosome}")
        names.append(fields[0])
    if names != expected_names:
        raise Refusal(f"Mask sample order differs from frozen order: {cohort}/{chromosome}")

    donor_lines = (directory / f"{cohort}.donors").read_text().splitlines()
    roles = []
    for line in donor_lines:
        fields = line.split("\t")
        if len(fields) != 2 or fields[1] not in ("D", "R"):
            raise Refusal(f"Malformed donors row: {cohort}/{chromosome}")
        roles.append(fields)
    if [row[0] for row in roles] != names:
        raise Refusal(f"Donor list order differs from ids: {cohort}/{chromosome}")
    for iid, role in roles:
        expected_role = "D" if iid in spec.donors else "R"
        if role != expected_role:
            raise Refusal(f"Donor/recipient role mismatch for {iid}")

    positions, sequences = _read_phase(
        directory / f"{cohort}.phase",
        names,
        spec.donors,
        eligible_names,
        sites,
        set(eligible_names),
        call_rows,
    )
    donor_sequences = tuple(sequences[: len(spec.donors)])
    recipient_sequences = tuple(sequences[len(spec.donors) :])

    rec_lines = (directory / f"{cohort}.rec").read_text().splitlines()
    if not rec_lines or rec_lines[0] != "start.pos recom.rate.perbp":
        raise Refusal(f"Bad rec header: {cohort}/{chromosome}")
    if len(rec_lines) - 1 != sites:
        raise Refusal(f"Rec row count mismatch: {cohort}/{chromosome}")
    rates = []
    for row_index, line in enumerate(rec_lines[1:]):
        fields = line.split("\t")
        if len(fields) != 2:
            raise Refusal(f"Malformed rec row: {cohort}/{chromosome}")
        try:
            position = int(fields[0])
            rate = float(fields[1])
        except ValueError as exc:
            raise Refusal(f"Malformed rec value: {cohort}/{chromosome}") from exc
        if position != positions[row_index] or not math.isfinite(rate) or rate < 0:
            raise Refusal(f"Rec map differs from phase: {cohort}/{chromosome}")
        rates.append(rate)

    marker_lines = (directory / f"{cohort}.markers.tsv").read_text().splitlines()
    if not marker_lines or marker_lines[0] != "chrom\tpos\tid\tref\talt":
        raise Refusal(f"Bad marker header: {cohort}/{chromosome}")
    if len(marker_lines) - 1 != sites:
        raise Refusal(f"Marker row count mismatch: {cohort}/{chromosome}")
    for row_index, line in enumerate(marker_lines[1:]):
        fields = line.split("\t")
        if (
            len(fields) != 5
            or fields[0] != chromosome
            or fields[3] not in ("A", "C", "G", "T")
            or fields[4] not in ("A", "C", "G", "T")
            or fields[3] == fields[4]
        ):
            raise Refusal(f"Malformed marker row: {cohort}/{chromosome}")
        try:
            position = int(fields[1])
        except ValueError as exc:
            raise Refusal(f"Non-integer marker position: {cohort}/{chromosome}") from exc
        if position != positions[row_index]:
            raise Refusal(f"Marker map differs from phase: {cohort}/{chromosome}")

    calls = tuple(row[1] for row in call_rows if row[3])
    return WindowMask(
        cohort=cohort,
        chromosome=chromosome,
        directory=directory,
        summary_sha256=sha256(summary_path),
        manifest_sha256=dict(contract.manifest_sha256),
        input_sha256=inputs,
        artifact_sha256=dict(outputs),
        markers=sites,
        donors=tuple(spec.donors),
        recipients=tuple(eligible_names),
        ineligible=tuple(ineligible),
        calls=calls,
        positions=positions,
        rates=tuple(rates),
        donor_sequences=donor_sequences,
        recipient_sequences=recipient_sequences,
    )


def score_arrays(donors, recipients, positions, rates, cells=CELLS):
    """Return raw log likelihoods, per-call scores and observed calls."""
    try:
        log_likelihood, calls = forward_grid(
            list(donors), list(recipients), positions, rates, cells
        )
    except ValueError as exc:
        raise Refusal(f"Grid math rejected mask arrays: {exc}") from exc
    if log_likelihood.shape != (len(recipients), len(cells)) or calls.shape != (
        len(recipients),
    ):
        raise Refusal("Grid math returned an unexpected shape")
    if not np.all(np.isfinite(log_likelihood)) or np.any(calls <= 0):
        raise Refusal("Grid math returned a nonfinite surface")
    normalized = log_likelihood / calls[:, None]
    if not np.all(np.isfinite(normalized)):
        raise Refusal("Normalized grid surface is nonfinite")
    return log_likelihood, normalized, calls


def score_window(mask):
    """Score all 20 frozen cells for one validated window mask."""
    log_likelihood, normalized, calls = score_arrays(
        mask.donor_sequences,
        mask.recipient_sequences,
        mask.positions,
        mask.rates,
    )
    observed = tuple(int(value) for value in calls)
    if observed != mask.calls:
        raise Refusal(f"Grid observed calls disagree for {mask.cohort}/{mask.chromosome}")
    recipients = list(mask.recipients)
    return {
        "cohort": mask.cohort,
        "subgenome": mask.chromosome[-1],
        "chromosome": mask.chromosome,
        "mask_dir": str(mask.directory),
        "mask_summary_sha256": mask.summary_sha256,
        "manifest_sha256": dict(mask.manifest_sha256),
        "input_sha256": dict(mask.input_sha256),
        "artifact_sha256": dict(mask.artifact_sha256),
        "markers": mask.markers,
        "donors": list(mask.donors),
        "recipients": recipients,
        "ineligible_recipients": list(mask.ineligible),
        "cells": [[float(ne), float(mu)] for ne, mu in CELLS],
        "log_likelihood": {
            iid: [float(value) for value in log_likelihood[index]]
            for index, iid in enumerate(recipients)
        },
        "normalized": {
            iid: [float(value) for value in normalized[index]]
            for index, iid in enumerate(recipients)
        },
        "calls": {
            iid: int(calls[index]) for index, iid in enumerate(recipients)
        },
        "gate_pass": True,
        "limits": LIMITS,
    }


def _jsonable_pooled(result):
    out = dict(result)
    if isinstance(result.get("surface"), dict):
        out["surface"] = [
            {"Ne": float(cell[0]), "mu": float(cell[1]), "value": float(value)}
            for cell, value in result["surface"].items()
        ]
    winner = dict(result.get("winner", {}))
    if isinstance(winner.get("cell"), tuple):
        winner["cell"] = [float(winner["cell"][0]), float(winner["cell"][1])]
    out["winner"] = winner
    return out


def _no_pool(reason):
    return {
        "surface": [],
        "winner": {"accepted": False, "reason": reason},
        "eligible": False,
        "accepted": False,
        "reason": reason,
    }


def run_cohort_subgenome(
    cohort,
    subgenome,
    *,
    contract=None,
    roots=None,
    output_root=GRID_ROOT,
):
    """Compute five window masks, pool them and write fresh audit artifacts."""
    contract = load_contract() if contract is None else contract
    roots = MaskRoots() if roots is None else roots
    spec = contract.cohorts.get(cohort)
    if spec is None:
        raise Refusal(f"Unknown frozen cohort: {cohort}")
    if subgenome not in SUBGENOMES:
        raise Refusal(f"Unknown subgenome: {subgenome}")
    windows = contract.subgenomes.get(subgenome)
    if not isinstance(windows, tuple) or len(windows) != 5 or len(set(windows)) != 5:
        raise Refusal(f"Frozen {subgenome} tuning windows are not complete")
    if any(not isinstance(chrom, str) or chrom[-1] != subgenome for chrom in windows):
        raise Refusal(f"Frozen {subgenome} tuning windows are malformed")

    out_dir = Path(output_root) / cohort / subgenome
    if out_dir.exists() or out_dir.is_symlink():
        raise FileExistsError(f"Fresh grid output directory required: {out_dir}")

    missing = [
        chrom
        for chrom in windows
        if not (mask_directory(chrom, contract, roots) / "summary.json").is_file()
    ]
    if missing:
        raise MissingWindows(missing)

    masks = [
        load_window_mask(cohort, chrom, contract, roots) for chrom in windows
    ]
    results = [score_window(mask) for mask in masks]

    eligible_sets = [set(mask.recipients) for mask in masks]
    common = [
        iid for iid in spec.tune if all(iid in eligible for eligible in eligible_sets)
    ]
    excluded = [
        {
            "sample": iid,
            "missing_windows": [
                mask.chromosome for mask in masks if iid not in mask.recipients
            ],
        }
        for iid in spec.tune
        if iid not in common
    ]

    scores = {}
    for result in results:
        for iid in common:
            values = result["normalized"].get(iid)
            if values is None or len(values) != len(CELLS):
                raise Refusal(f"Missing pooled score for {iid}/{result['chromosome']}")
            for cell, value in zip(CELLS, values):
                scores[(result["chromosome"], iid, cell)] = value

    classes = None
    pooled_result = None
    if spec.classes is not None:
        classes = {iid: spec.classes[iid] for iid in common}
        if not common:
            pooled_result = _no_pool("no_common_recipients")
        elif set(classes.values()) != {"CL", "LR"}:
            pooled_result = _no_pool("missing_joint_class")
        else:
            pooled_result = pooled(
                scores, tuple(windows), tuple(common), classes=classes
            )
    else:
        if not common:
            pooled_result = _no_pool("no_common_recipients")
        else:
            pooled_result = pooled(scores, tuple(windows), tuple(common))

    summary = {
        "cohort": cohort,
        "subgenome": subgenome,
        "output_dir": str(out_dir),
        "windows": list(windows),
        "common_recipients": common,
        "window_eligible": {
            mask.chromosome: list(mask.recipients) for mask in masks
        },
        "excluded_from_pool": excluded,
        "classes": classes,
        "cells": [[float(ne), float(mu)] for ne, mu in CELLS],
        "pooled": _jsonable_pooled(pooled_result),
        "mask_summary_sha256": {
            mask.chromosome: mask.summary_sha256 for mask in masks
        },
        "input_sha256": {
            mask.chromosome: dict(mask.input_sha256) for mask in masks
        },
        "manifest_sha256": dict(contract.manifest_sha256),
        "window_files": [],
        "limits": LIMITS,
    }

    out_dir.mkdir(parents=True)
    window_files = []
    for result in results:
        name = f"window_{result['chromosome']}.json"
        path = out_dir / name
        with path.open("x") as handle:
            json.dump(result, handle, indent=2, sort_keys=True, allow_nan=False)
            handle.write("\n")
        window_files.append(
            {
                "name": name,
                "chromosome": result["chromosome"],
                "sha256": sha256(path),
            }
        )
    summary["window_files"] = window_files
    summary_path = out_dir / "summary.json"
    with summary_path.open("x") as handle:
        json.dump(summary, handle, indent=2, sort_keys=True, allow_nan=False)
        handle.write("\n")
    return summary


def _parser():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", required=True, choices=COHORTS)
    parser.add_argument("--sg", required=True, choices=SUBGENOMES)
    parser.add_argument("--output-root", type=Path, default=GRID_ROOT)
    return parser


def main(argv=None):
    args = _parser().parse_args(argv)
    try:
        summary = run_cohort_subgenome(
            args.cohort,
            args.sg,
            output_root=args.output_root,
        )
    except (Refusal, FileExistsError, FileNotFoundError, json.JSONDecodeError) as exc:
        print(f"refused: {exc}", file=sys.stderr)
        return 2
    pooled_result = summary["pooled"]
    print(
        json.dumps(
            {
                "cohort": summary["cohort"],
                "subgenome": summary["subgenome"],
                "output_dir": summary["output_dir"],
                "eligible": pooled_result.get("eligible"),
                "accepted": pooled_result.get("accepted"),
                "reason": pooled_result.get("reason"),
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
