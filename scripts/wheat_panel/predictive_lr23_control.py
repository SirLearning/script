#!/usr/bin/env python3
"""Prepare or run official four-corner controls for lr23_transfer.

The target is the frozen training-only lr23_transfer cohort: 23 fixed donors
and 11 fixed LR tuning recipients, never the LR24 OOB self-exclusion model.
This module reuses the frozen mask validation in predictive_grid_run, the
independent normalized forward check in predictive_oob_corners, and the same
official CP invocation pattern as the existing multi/cohort controls.

The default action is a read-only, in-memory dry plan.  Real official jobs run
only with --execute and write to a fresh output root.
"""

import argparse
import json
import math
import os
import re
import signal
import subprocess
import sys
import time
from pathlib import Path

from cp_likelihood_toy import RUN, space
from inventory import sha256
from multiregion_lr24_cp import CP, limit
from predictive_grid_run import (
    ROOT,
    MaskRoots,
    Refusal,
    WindowMask,
    load_contract,
    load_window_mask,
)
from predictive_oob_corners import forward

CHROMS = ("chr1A", "chr1B", "chr1D")
COHORT = "lr23_transfer"
CORNERS = tuple((ne, mu) for ne in (10, 100000) for mu in (0.0001, 0.1))
STATES = ("observed", "masked")
GROUPS = ("multi", "single0", "single1")
DEFAULT_OUTPUT_ROOT = ROOT / "lr23_control_v1"
ABS_TOL = 1e-6
CALL_TOL = 1e-8
EXPECTED_DONORS = 23
EXPECTED_TUNE = 11


def _finite(value):
    return isinstance(value, (int, float)) and math.isfinite(float(value))


def check_similarity(left, right, calls, label):
    """Check the frozen absolute and per-observed-call tolerances."""
    if not _finite(left) or not _finite(right):
        raise Refusal(f"Nonfinite likelihood in {label}")
    if not isinstance(calls, int) or calls <= 0:
        raise Refusal(f"Invalid observed-call denominator in {label}")
    difference = abs(float(left) - float(right))
    per_call = difference / calls
    if difference > ABS_TOL or per_call > CALL_TOL:
        raise Refusal(
            f"Likelihood mismatch in {label}: abs={difference:.3g}, "
            f"per_call={per_call:.3g}"
        )
    return {"absolute_difference": difference, "per_call_difference": per_call}


def first_nonmissing(sequence):
    for index, base in enumerate(sequence):
        if base in "01":
            return index
    return None


def masked_sequence(sequence, index):
    if index is None or index < 0 or index >= len(sequence) or sequence[index] not in "01":
        raise Refusal("Masked site is not an observed base")
    return sequence[:index] + "9" + sequence[index + 1 :]


def _corner_tag(ne, mu):
    return f"n{ne}_m{str(mu).replace('.', 'p')}"


def write_masked_phase(mask, recipient_index, site_index, destination):
    """Write a full copy of the validated phase with one recipient base set to 9."""
    source = mask.directory / f"{COHORT}.phase"
    lines = source.read_text().splitlines()
    if len(lines) < 4:
        raise Refusal(f"Malformed phase for {mask.chromosome}")
    header = lines[:3]
    rows = lines[3:]
    expected_names = len(mask.donors) + len(mask.recipients)
    if len(rows) != expected_names:
        raise Refusal(f"Phase row count differs for {mask.chromosome}")
    row_index = len(mask.donors) + recipient_index
    original = mask.recipient_sequences[recipient_index]
    if row_index >= len(rows) or rows[row_index] != original:
        raise Refusal(f"Recipient row differs from validated phase for {mask.chromosome}")
    replacement = masked_sequence(original, site_index)
    rows[row_index] = replacement
    destination = Path(destination)
    with destination.open("x") as handle:
        handle.write("\n".join(header + rows) + "\n")


def build_plan(contract=None, roots=None, output_root=DEFAULT_OUTPUT_ROOT, *, check_fresh=False):
    """Validate all three lr23 masks and return an in-memory control plan."""
    contract = load_contract() if contract is None else contract
    roots = MaskRoots() if roots is None else roots
    spec = contract.cohorts.get(COHORT)
    if spec is None:
        raise Refusal(f"Frozen cohort is absent: {COHORT}")
    if len(spec.donors) != EXPECTED_DONORS or len(spec.tune) != EXPECTED_TUNE:
        raise Refusal(
            f"lr23_transfer must use {EXPECTED_DONORS} donors and "
            f"{EXPECTED_TUNE} tuning recipients"
        )
    if set(spec.donors) & set(spec.tune):
        raise Refusal("lr23_transfer donors and tuning recipients overlap")
    if not set(spec.donors + spec.tune) <= set(contract.training_ids):
        raise Refusal("lr23_transfer contains a nontraining ID")
    recipients = tuple(spec.tune[:2])
    if len(set(recipients)) != 2:
        raise Refusal("lr23_transfer needs two distinct fixed recipients")
    if set(recipients) & set(spec.donors):
        raise Refusal("A fixed lr23 recipient is also a donor")

    output_root = Path(output_root).resolve()
    if check_fresh and (output_root.exists() or output_root.is_symlink()):
        raise FileExistsError(f"Fresh output root required: {output_root}")

    masks = {}
    masked = {}
    mask_summaries = {}
    for chromosome in CHROMS:
        mask = load_window_mask(COHORT, chromosome, contract, roots)
        if tuple(mask.donors) != tuple(spec.donors):
            raise Refusal(f"Mask donor order differs for {chromosome}")
        if len(mask.donors) != EXPECTED_DONORS:
            raise Refusal(f"Mask donor count differs for {chromosome}")
        missing = [iid for iid in recipients if iid not in mask.recipients]
        if missing:
            raise Refusal(f"Fixed recipient is not eligible for {chromosome}: {missing}")
        recipient_index = mask.recipients.index(recipients[0])
        other_index = mask.recipients.index(recipients[1])
        original = mask.recipient_sequences[recipient_index]
        site_index = first_nonmissing(original)
        if site_index is None:
            raise Refusal(f"No observed base in first recipient for {chromosome}")
        calls0 = mask.calls[recipient_index]
        calls1 = mask.calls[other_index]
        if calls0 <= 0 or calls1 <= 0:
            raise Refusal(f"Zero observed calls for a fixed recipient at {chromosome}")
        masks[chromosome] = mask
        masked[chromosome] = {
            "sample": recipients[0],
            "recipient_sequence_index": recipient_index,
            "row_index": len(mask.donors) + recipient_index,
            "first_nonmissing_index": site_index,
            "observed_calls": calls0,
            "masked_calls": calls0 - 1,
        }
        mask_summaries[chromosome] = {
            "directory": str(mask.directory),
            "summary_sha256": mask.summary_sha256,
            "input_sha256": dict(mask.input_sha256),
            "artifact_sha256": dict(mask.artifact_sha256),
            "markers": mask.markers,
            "donors": list(mask.donors),
            "recipients": list(mask.recipients),
            "ineligible": list(mask.ineligible),
            "calls": list(mask.calls),
        }

    task_count = len(CHROMS) * len(CORNERS) * len(STATES) * len(GROUPS)
    return {
        "cohort": COHORT,
        "mode": "training_multi_single_non_oob",
        "non_oob": True,
        "chromosomes": list(CHROMS),
        "donors": list(spec.donors),
        "donor_count": len(spec.donors),
        "tune_count": len(spec.tune),
        "recipients": list(recipients),
        "corners": [{"Ne": ne, "mu": mu} for ne, mu in CORNERS],
        "states": list(STATES),
        "groups": list(GROUPS),
        "task_count": task_count,
        "tasks_by_chromosome": len(CORNERS) * len(STATES) * len(GROUPS),
        "task_axes": {
            "chromosomes": list(CHROMS),
            "corners": [{"Ne": ne, "mu": mu} for ne, mu in CORNERS],
            "states": list(STATES),
            "groups": list(GROUPS),
            "official_i": 0,
            "seed": 20261219,
        },
        "masked": masked,
        "mask_summaries": mask_summaries,
        "manifest_sha256": dict(contract.manifest_sha256),
        "freeze_sha256": contract.manifest_sha256["freeze"],
        "export_sha256": contract.manifest_sha256["export"],
        "output_root": str(output_root),
        "output_root_exists": output_root.exists() or output_root.is_symlink(),
        "thresholds": {"absolute": ABS_TOL, "per_called_site": CALL_TOL},
        "limits": (
            "Training-only lr23_transfer directional numeric control with 23 "
            "fixed donors and two fixed LR tuning recipients. This is not the "
            "LR24 OOB self-exclusion model. Observed and first-nonmissing-to-9 "
            "masked states are compared at four fixed grid corners; official "
            "multi/single and independent normalized-forward checks are "
            "computational validation, not parameter selection or independence."
        ),
        # Kept in memory for execution only; dry_payload removes this key.
        "masks": masks,
    }


def dry_payload(plan):
    """Return the JSON-safe dry-run view without in-memory mask objects."""
    return {key: value for key, value in plan.items() if key != "masks"}


def _read_emprob(path, selected, ne, mu):
    lines = path.read_text().splitlines()
    if len(lines) != 2 * len(selected):
        raise Refusal(f"Unexpected EMPAR row count: {path}")
    values = {}
    for index in range(0, len(lines), 2):
        if not lines[index].startswith("EMPAR for "):
            raise Refusal(f"Malformed EMPAR header: {path}")
        iid = lines[index][10:]
        fields = lines[index + 1].split()
        if (
            iid in values
            or len(fields) != 4
            or fields[0] != "0"
            or float(fields[2]) != float(ne)
            or not math.isclose(float(fields[3]), mu, abs_tol=1e-10)
            or not _finite(float(fields[1]))
        ):
            raise Refusal(f"Invalid fixed likelihood row: {path}")
        values[iid] = float(fields[1])
    if set(values) != set(selected):
        raise Refusal(f"Recipient set differs from EMPAR rows: {path}")
    return values


def _read_matrix(path, selected, donors):
    lines = path.read_text().splitlines()
    if len(lines) != len(selected) + 1:
        raise Refusal(f"Unexpected chunkcount row count: {path}")
    header = lines[0].split()
    if (
        not header
        or header[0] != "Recipient"
        or len(header) != len(donors) + 1
        or set(header[1:]) != set(donors)
        or len(set(header[1:])) != len(donors)
    ):
        raise Refusal(f"Donor header mismatch: {path}")
    rows = [line.split() for line in lines[1:]]
    if (
        len(rows) != len(selected)
        or {row[0] for row in rows} != set(selected)
        or any(len(row) != len(donors) + 1 for row in rows)
    ):
        raise Refusal(f"Donor/recipient matrix mismatch: {path}")
    return header


def _run_task(mask, state, group, ne, mu, recipients, phase_path, prefix):
    selected = list(recipients) if group == "multi" else [recipients[int(group[-1])]]
    log = Path(str(prefix) + ".stdout")
    status = Path(str(prefix) + ".status.json")
    config = Path(str(prefix) + ".donors")
    if list(prefix.parent.glob(prefix.name + "*")):
        raise FileExistsError(f"Existing control prefix: {prefix}")
    space(256 * 1024**2)
    with config.open("x") as handle:
        for iid in mask.donors:
            handle.write(f"{iid}\tD\n")
        for iid in selected:
            handle.write(f"{iid}\tR\n")
    ids = mask.directory / f"{COHORT}.ids"
    rec = mask.directory / f"{COHORT}.rec"
    argv = [
        str(CP),
        "cp",
        "-j",
        "-f",
        str(config),
        "0",
        "0",
        "-i",
        "0",
        "-n",
        str(ne),
        "-M",
        str(mu),
        "-s",
        "0",
        "-S",
        "20261219",
        "-g",
        str(phase_path),
        "-t",
        str(ids),
        "-r",
        str(rec),
        "-o",
        str(prefix),
    ]
    env = os.environ.copy()
    env.update(
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
        NUMBA_NUM_THREADS="1",
    )
    start = time.monotonic()
    reason = None
    with log.open("x") as handle:
        proc = subprocess.Popen(
            ["/usr/bin/time", "-v", *argv],
            stdout=handle,
            stderr=subprocess.STDOUT,
            cwd=str(RUN),
            env=env,
            preexec_fn=limit,
            start_new_session=True,
        )
        try:
            child_cwd = os.readlink(f"/proc/{proc.pid}/cwd")
            if child_cwd != str(RUN):
                raise Refusal("Official CP child cwd mismatch")
            while True:
                try:
                    proc.wait(timeout=0.5)
                except subprocess.TimeoutExpired:
                    pass
                try:
                    space(0)
                except OSError as exc:
                    reason = str(exc)
                    try:
                        os.killpg(proc.pid, signal.SIGTERM)
                    except ProcessLookupError:
                        pass
                    proc.wait()
                    break
                if proc.returncode is not None:
                    break
        except BaseException:
            try:
                os.killpg(proc.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
            proc.wait()
            raise
    row = {
        "chromosome": mask.chromosome,
        "state": state,
        "group": group,
        "Ne": ne,
        "mu": mu,
        "argv": argv,
        "exit": proc.returncode,
        "space_stop": reason,
        "child_cwd": child_cwd,
        "elapsed_seconds": time.monotonic() - start,
        "stdout_sha256": sha256(log),
    }
    try:
        if proc.returncode != 0 or reason:
            raise Refusal("Official CP failed or storage stopped")
        text = log.read_text()
        if f"num donor pops = {len(mask.donors)}" not in text:
            raise Refusal("Official donor count mismatch")
        values = _read_emprob(Path(str(prefix) + ".EMprobs.out"), selected, ne, mu)
        _read_matrix(Path(str(prefix) + ".chunkcounts.out"), selected, mask.donors)
        target_indexes = {
            iid: mask.recipients.index(iid) for iid in selected
        }
        checks = []
        for iid in selected:
            target = mask.recipient_sequences[target_indexes[iid]]
            if state == "masked" and iid == recipients[0]:
                site_index = first_nonmissing(target)
                target = masked_sequence(target, site_index)
            calls = sum(base in "01" for base in target)
            vector = forward(mask.donor_sequences, target, mask.positions, mask.rates, ne, mu)
            similarity = check_similarity(
                values[iid], vector, calls, f"official/vector {mask.chromosome}/{iid}"
            )
            checks.append(
                {
                    "sample": iid,
                    "calls": calls,
                    "official": values[iid],
                    "vector": vector,
                    **similarity,
                }
            )
        match = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", text)
        row.update(
            {
                "validated": True,
                "likelihoods": values,
                "observed_calls": {iid: sum(base in "01" for base in (
                    mask.recipient_sequences[target_indexes[iid]]
                    if state == "observed" or iid != recipients[0]
                    else masked_sequence(
                        mask.recipient_sequences[target_indexes[iid]],
                        first_nonmissing(mask.recipient_sequences[target_indexes[iid]]),
                    )
                )) for iid in selected},
                "vector_checks": checks,
                "EM_sha256": sha256(Path(str(prefix) + ".EMprobs.out")),
                "matrix_sha256": sha256(Path(str(prefix) + ".chunkcounts.out")),
                "config_sha256": sha256(config),
                "rss_kib": int(match.group(1)) if match else None,
            }
        )
    except Exception as exc:
        row.update({"validated": False, "error": str(exc)})
    with status.open("x") as handle:
        json.dump(row, handle, indent=2, allow_nan=False)
        handle.write("\n")
    print(
        json.dumps(
            {
                "chromosome": mask.chromosome,
                "state": state,
                "group": group,
                "Ne": ne,
                "mu": mu,
                "validated": row["validated"],
                "error": row.get("error"),
            }
        ),
        flush=True,
    )
    if not row["validated"]:
        raise Refusal(row.get("error", "Official control failed"))
    return row


def run_plan(plan):
    """Run all planned official jobs and write new audit artifacts."""
    manifest = plan["manifest_sha256"]
    output_root = Path(plan["output_root"])
    if output_root.exists() or output_root.is_symlink():
        raise FileExistsError(f"Fresh output root required: {output_root}")
    space(64 * 1024**2)
    output_root.mkdir(parents=True)
    results = {}
    checks = []
    masked_hashes = {}
    for chromosome in CHROMS:
        mask = plan["masks"][chromosome]
        meta = plan["masked"][chromosome]
        chromosome_root = output_root / chromosome
        chromosome_root.mkdir()
        masked_path = chromosome_root / "masked.phase"
        write_masked_phase(
            mask,
            meta["recipient_sequence_index"],
            meta["first_nonmissing_index"],
            masked_path,
        )
        masked_hashes[chromosome] = sha256(masked_path)
        for state in STATES:
            phase_path = (
                mask.directory / f"{COHORT}.phase"
                if state == "observed"
                else masked_path
            )
            for corner_index, (ne, mu) in enumerate(CORNERS):
                for group in GROUPS:
                    prefix = chromosome_root / (
                        f"{state}_{group}_{_corner_tag(ne, mu)}"
                    )
                    row = _run_task(
                        mask,
                        state,
                        group,
                        ne,
                        mu,
                        plan["recipients"],
                        phase_path,
                        prefix,
                    )
                    results[(chromosome, state, corner_index, group)] = row
                    checks.extend(row["vector_checks"])

    comparisons = []
    for chromosome in CHROMS:
        for state in STATES:
            for corner_index, (ne, mu) in enumerate(CORNERS):
                multi = results[(chromosome, state, corner_index, "multi")]
                for index, iid in enumerate(plan["recipients"]):
                    single = results[
                        (chromosome, state, corner_index, f"single{index}")
                    ]
                    left = multi["likelihoods"][iid]
                    right = single["likelihoods"][iid]
                    calls = multi["observed_calls"][iid]
                    similarity = check_similarity(
                        left, right, calls, f"multi/single {chromosome}/{iid}"
                    )
                    comparisons.append(
                        {
                            "chromosome": chromosome,
                            "state": state,
                            "Ne": ne,
                            "mu": mu,
                            "sample": iid,
                            "observed_calls": calls,
                            "multi": left,
                            "single": right,
                            **similarity,
                        }
                    )
    rows = list(results.values())
    summary = {
        "cohort": COHORT,
        "mode": plan["mode"],
        "non_oob": True,
        "chromosomes": list(CHROMS),
        "donors": plan["donors"],
        "recipients": plan["recipients"],
        "corners": plan["corners"],
        "states": list(STATES),
        "groups": list(GROUPS),
        "task_count": len(rows),
        "official_vector_check_count": len(checks),
        "multi_single_check_count": len(comparisons),
        "max_official_vector_abs": max(x["absolute_difference"] for x in checks),
        "max_official_vector_per_call": max(x["per_call_difference"] for x in checks),
        "max_multi_single_abs": max(x["absolute_difference"] for x in comparisons),
        "max_multi_single_per_call": max(
            x["per_call_difference"] for x in comparisons
        ),
        "elapsed_seconds": sum(x["elapsed_seconds"] for x in rows),
        "peak_rss_kib": max((x["rss_kib"] or 0) for x in rows),
        "masked": plan["masked"],
        "masked_phase_sha256": masked_hashes,
        "thresholds": plan["thresholds"],
        "freeze_sha256": manifest["freeze"],
        "export_sha256": manifest["export"],
        "keep_sha256": manifest["keep"],
        "map_plan_sha256": manifest["map_plan"],
        "v4_plan_sha256": manifest["v4_plan"],
        "mask_summary_sha256": {
            chrom: plan["mask_summaries"][chrom]["summary_sha256"] for chrom in CHROMS
        },
        "mask_input_sha256": {
            chrom: plan["mask_summaries"][chrom]["input_sha256"] for chrom in CHROMS
        },
        "mask_artifact_sha256": {
            chrom: plan["mask_summaries"][chrom]["artifact_sha256"]
            for chrom in CHROMS
        },
        "CP_sha256": sha256(CP),
        "script_sha256": sha256(Path(__file__).resolve()),
        "output_root": str(output_root),
        "all_pass": True,
        "limits": plan["limits"],
    }
    summary_path = output_root / "summary.json"
    with summary_path.open("x") as handle:
        json.dump(summary, handle, indent=2, allow_nan=False)
        handle.write("\n")
    print(
        json.dumps(
            {
                "all_pass": True,
                "task_count": len(rows),
                "summary_sha256": sha256(summary_path),
            }
        ),
        flush=True,
    )
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--execute",
        action="store_true",
        help="run the 72 official controls and write new outputs (default: dry-run)",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="explicitly request the default in-memory plan (writes nothing)",
    )
    parser.add_argument(
        "--output-root",
        type=Path,
        default=DEFAULT_OUTPUT_ROOT,
        help="fresh output root used only with --execute",
    )
    args = parser.parse_args(argv)
    if args.execute and args.dry_run:
        parser.error("--execute and --dry-run are mutually exclusive")
    try:
        contract = load_contract()
        plan = build_plan(
            contract,
            MaskRoots(),
            args.output_root,
            check_fresh=bool(args.execute),
        )
        if args.execute:
            if plan["output_root_exists"]:
                raise FileExistsError(f"Fresh output root required: {plan['output_root']}")
            run_plan(plan)
        else:
            print(json.dumps(dry_payload(plan), indent=2, sort_keys=True))
        return 0
    except (Refusal, FileExistsError, FileNotFoundError, json.JSONDecodeError) as exc:
        print(f"refused: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
