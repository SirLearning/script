#!/usr/bin/env python3
"""R88 remaining-23 stability batch runner and conditional-metrics program.

The existing R84/R87 ``pilot_v1`` tree is input-only.  This module accepts the
R84 first probe as a completed, fixed result, verifies it read-only, and runs
only the other 23 frozen ChromoPainter combinations under a fresh batch root.
It never changes the old manifest or the old first probe.

The default mode is a dry preflight.  Real ChromoPainter calls require the
explicit ``run-remaining --execute`` entry.  A successful batch writes one
independent status/log/resource record per combination and then computes
per-recipient and paired conditional metrics.  No metric or pair selects a
parameter or pools the chr1A and chr1D subgenomes.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import predictive_grid_official as official
import stability_inputs as si
import stability_pilot as sp

Refusal = sp.Refusal

RUN_DIR = sp.RUN_DIR
PILOT_ROOT = sp.PILOT_ROOT
BATCH_ROOT = RUN_DIR / "batch_v1"
BATCH_SCRIPT = Path(__file__).resolve()
RUNNER_IMPL = Path(sp.__file__).resolve()
RUNNER_IMPL_SHA = "b93cc5539ae39911d2606aae91937e565f51f052cfb9f3dc4bdfe2b2f6e80656"
SOURCE_MANIFEST_SHA = "108c4fcbd621b11d4cc0fcbcc74934be3a3e786102bc6765437a0dee2ad23c0c"
FIRST_STATUS_SHA = "ad073f7cd9b58dc4960d18cfff27dbc7d37c5204b67706efec8b6876bdb66b6e"
FIRST_CHUNKCOUNTS_SHA = "a5e6aedb2ed4fbb95f168c2e5e68361baf9844f15d77cb91cd4f229bd78fcd8d"
FIRST_EMPROBS_SHA = "4afac5cc710825c69c59887d5112341c9ac8214d9073aec01487a3cb5d7065a5"
FIRST_READBACK_SHA = "14d05214b7468e7cecd442c85b6fc475847b5358883d77c3ec6273ce5e78e181"

FIRST_FORMAT = "56run_wheat_cp_stability_pilot_v1_probe"
FIRST_READBACK_FORMAT = "56run_wheat_cp_stability_pilot_v1_independent_readback"
BATCH_FORMAT = "56run_wheat_cp_stability_batch_v1"
BATCH_STATUS_FORMAT = "56run_wheat_cp_stability_batch_v1_probe"
BATCH_SUMMARY_FORMAT = "56run_wheat_cp_stability_batch_v1_summary"
BATCH_MANIFEST_NAME = "batch_manifest.json"
BATCH_SUMMARY_NAME = "summary.json"
BATCH_VECTOR_TSV = "vector_metrics.tsv"
BATCH_DONOR_TSV = "donor_metrics.tsv"
BATCH_CONTRAST_TSV = "contrast_metrics.tsv"
BATCH_README = "README.md"
FIRST_READBACK_NAME = "independent_readback.json"
REMOVED_DONOR = "ABD_0339"
TIE_TOL = 1e-12
MISSING_TOKENS = frozenset({"", "NA", "N/A", "NULL", ".", "-"})


def _expected_counts() -> dict[str, Any]:
    windows = len(sp.WINDOW_SPECS)
    panels = len(sp.PANELS)
    densities = len(sp.DENSITIES)
    params = len(sp.PARAMS)
    recipients = len(sp.EXPECTED_RECIPIENTS)
    base = windows * panels * densities * params
    unique_target = windows * densities * recipients
    conditions = base * recipients
    panel_conditions = conditions
    native = conditions
    common23 = conditions
    top_summaries = 2 * conditions
    abd_mass = windows * densities * params * recipients
    donor_pairs = windows * densities * params * recipients
    density_pairs = windows * panels * params * recipients * 2
    param_pairs = windows * panels * densities * recipients
    total_pairs = donor_pairs + density_pairs + param_pairs
    lr24_donors = len(sp.EXPECTED_LR24_DONORS)
    lr23_donors = lr24_donors - 1
    native_donor_rows = (
        windows * densities * params * recipients * (lr24_donors + lr23_donors)
    )
    common23_donor_rows = conditions * lr23_donors
    by_window = {}
    for chrom in sp.WINDOW_SPECS:
        by_window[chrom] = {
            "unique_target_conditions": densities * recipients,
            "condition_count": panels * densities * params * recipients,
            "native_vector_count": panels * densities * params * recipients,
            "common23_vector_count": panels * densities * params * recipients,
            "top_summary_count": 2 * panels * densities * params * recipients,
            "abd0339_mass_count": densities * params * recipients,
            "native_donor_share_row_count": densities
            * params
            * recipients
            * (lr24_donors + lr23_donors),
            "common23_donor_share_row_count": panels
            * densities
            * params
            * recipients
            * lr23_donors,
            "donor_share_row_count": densities
            * params
            * recipients
            * (lr24_donors + lr23_donors)
            + panels * densities * params * recipients * lr23_donors,
            "donor_panel_pair_count": densities * params * recipients,
            "density_pair_count": panels * params * recipients * 2,
            "fixed_parameter_pair_count": panels * densities * recipients,
            "matched_pair_count": densities * params * recipients + panels * params * recipients * 2 + panels * densities * recipients,
        }
    by_recipient = {}
    for recipient in sp.EXPECTED_RECIPIENTS:
        by_recipient[recipient] = {
            "unique_target_conditions": windows * densities,
            "condition_count": windows * panels * densities * params,
            "native_vector_count": windows * panels * densities * params,
            "common23_vector_count": windows * panels * densities * params,
            "top_summary_count": 2 * windows * panels * densities * params,
            "abd0339_mass_count": windows * densities * params,
            "native_donor_share_row_count": windows
            * densities
            * params
            * (lr24_donors + lr23_donors),
            "common23_donor_share_row_count": windows
            * panels
            * densities
            * params
            * lr23_donors,
            "donor_share_row_count": windows
            * densities
            * params
            * (lr24_donors + lr23_donors)
            + windows * panels * densities * params * lr23_donors,
            "donor_panel_pair_count": windows * densities * params,
            "density_pair_count": windows * panels * params * 2,
            "fixed_parameter_pair_count": windows * panels * densities,
            "matched_pair_count": windows * densities * params + windows * panels * params * 2 + windows * panels * densities,
        }
    return {
        "base_commands": base,
        "first_read_only": 1,
        "remaining_executed": base - 1,
        "unique_target_conditions": unique_target,
        "condition_count": conditions,
        "panel_condition_count": panel_conditions,
        "native_vector_count": native,
        "common23_vector_count": common23,
        "top_summary_count": top_summaries,
        "abd0339_mass_count": abd_mass,
        "donor_panel_pair_count": donor_pairs,
        "density_pair_count": density_pairs,
        "fixed_parameter_pair_count": param_pairs,
        "matched_pair_count": total_pairs,
        "native_donor_share_row_count": native_donor_rows,
        "common23_donor_share_row_count": common23_donor_rows,
        "donor_share_row_count": native_donor_rows + common23_donor_rows,
        "by_window": by_window,
        "by_recipient": by_recipient,
    }


def _argv_hash(tokens: Sequence[str]) -> str:
    return hashlib.sha256(
        json.dumps(list(tokens), separators=(",", ":"), ensure_ascii=True).encode()
    ).hexdigest()


def _batch_script_entry() -> dict[str, str]:
    sp._assert_real_file(BATCH_SCRIPT, "batch script")
    return {"path": str(BATCH_SCRIPT), "sha256": si.sha256_file(BATCH_SCRIPT)}


def _json_read(path: Path, label: str) -> Any:
    sp._assert_real_file(path, label)

    def no_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        data: dict[str, Any] = {}
        for key, value in pairs:
            if key in data:
                raise Refusal(f"{label} has a duplicate JSON key: {key}")
            data[key] = value
        return data

    def reject_constant(value: str) -> None:
        raise Refusal(f"{label} contains a nonstandard JSON constant: {value}")

    try:
        return json.loads(
            path.read_text(),
            object_pairs_hook=no_duplicates,
            parse_constant=reject_constant,
        )
    except Refusal:
        raise
    except Exception as exc:
        raise Refusal(f"{label} is not valid JSON: {path}") from exc


def _write_json(path: Path, obj: Any) -> None:
    sp._write_exclusive(path, sp._json_text(obj))


def _assert_hash(path: Path, expected: str, role: str) -> str:
    sp._assert_real_file(path, role)
    actual = si.sha256_file(path)
    if actual != expected:
        raise Refusal(f"{role} SHA-256 changed: {path} (expected {expected}, found {actual})")
    return actual


def _abstain(reasons: Iterable[str], **extra: Any) -> dict[str, Any]:
    out = {
        "status": "ABSTAINED",
        "reasons": list(reasons),
        "total": None,
        "shares": {},
    }
    out.update(extra)
    return out


def _normalize(values: Mapping[str, Any], donors: Sequence[str]) -> dict[str, Any]:
    """Normalize a donor row without imputation, clipping, or zero fill."""
    donors = list(donors)
    if not donors:
        raise Refusal("Normalization requires a nonempty donor order")
    if len(donors) != len(set(donors)):
        raise Refusal("Normalization donor order contains duplicates")
    missing: list[str] = []
    nonfinite: list[str] = []
    numbers: dict[str, float] = {}
    for donor in donors:
        if donor not in values or values[donor] is None:
            missing.append(donor)
            continue
        value = values[donor]
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise Refusal(f"Normalization value is not numeric: {donor}")
        number = float(value)
        if number < 0.0:
            raise Refusal(f"Normalization value is negative: {donor}")
        if not math.isfinite(number):
            nonfinite.append(donor)
            continue
        numbers[donor] = number
    if missing or nonfinite:
        reasons = [f"MISSING_DONOR:{donor}" for donor in missing]
        reasons.extend(f"NONFINITE_VALUE:{donor}" for donor in nonfinite)
        return _abstain(reasons)
    total = math.fsum(numbers.values())
    if not math.isfinite(total):
        return _abstain(["ROW_SUM_NOT_FINITE"])
    if total <= 0.0:
        return _abstain(["ROW_SUM_NOT_POSITIVE"])
    return {
        "status": "OK",
        "reasons": [],
        "total": total,
        "shares": {donor: numbers[donor] / total for donor in donors},
    }


def _top_summary(shares: Mapping[str, float], donor_order: Sequence[str]) -> dict[str, Any]:
    order = list(donor_order)
    if set(shares) != set(order):
        raise Refusal("Top-donor shares differ from the required donor support")
    if any(not math.isfinite(shares[donor]) or shares[donor] < 0.0 for donor in order):
        raise Refusal("Top-donor share is not finite and nonnegative")
    rank = {donor: index for index, donor in enumerate(order)}
    ranked = sorted(order, key=lambda donor: (-shares[donor], rank[donor]))
    first = shares[ranked[0]]
    top1 = [donor for donor in ranked if abs(shares[donor] - first) <= TIE_TOL]
    top1_tied = len(top1) > 1
    if len(ranked) > 1:
        second = shares[ranked[1]]
        margin = 0.0 if top1_tied else first - second
    else:
        second = 0.0
        margin = 0.0
    if len(ranked) >= 3:
        cutoff = shares[ranked[2]]
        top3 = [
            donor
            for donor in ranked
            if shares[donor] > cutoff or abs(shares[donor] - cutoff) <= TIE_TOL
        ]
    else:
        cutoff = 0.0
        top3 = list(ranked)
    at_cutoff = [donor for donor in ranked if abs(shares[donor] - cutoff) <= TIE_TOL]
    return {
        "top1": {
            "donor_ids": top1,
            "shares": [shares[donor] for donor in top1],
            "tied": top1_tied,
        },
        "top3": {
            "donor_ids": top3,
            "shares": [shares[donor] for donor in top3],
            "tied": len(at_cutoff) > 1,
            "cutoff_share": cutoff,
        },
        "top1_margin": margin,
        "top1_second_share": second,
    }


def _tvd(first: Mapping[str, float], second: Mapping[str, float]) -> float:
    if set(first) != set(second):
        raise Refusal("TVD vectors do not have the same donor support")
    total = 0.0
    for donor in sorted(first):
        a = first[donor]
        b = second[donor]
        if any(not math.isfinite(value) or value < 0.0 for value in (a, b)):
            raise Refusal(f"TVD value is not finite and nonnegative: {donor}")
        total += abs(a - b)
    return 0.5 * total


def _chunkcounts(
    text: str,
    donors: Sequence[str],
    recipients: Sequence[str],
) -> dict[str, Any]:
    # The upstream official parser rejects nonfinite values, blank fields, and
    # short rows before a per-recipient abstention decision could be made.
    # Structure and identity remain hard failures here; value-level missing,
    # nonfinite, and zero-sum rows are retained with an explicit ABSTAINED state.
    donor_order = list(donors)
    recipient_order = list(recipients)
    lines = text.splitlines()
    if len(lines) != len(recipient_order) + 1:
        raise Refusal("Chunkcounts row count differs")
    tab_delimited = "\t" in lines[0]
    header = [
        field.strip() for field in (lines[0].split("\t") if tab_delimited else lines[0].split())
    ]
    if not header or header[0] != "Recipient":
        raise Refusal("Chunkcounts header is malformed")
    if header[1:] != donor_order:
        raise Refusal("Chunkcounts donor order differs")
    rows: list[dict[str, Any]] = []
    row_statuses: list[str] = []
    row_reasons: list[list[str]] = []
    row_sums: list[float | None] = []
    missing_value_count = 0
    nonfinite_value_count = 0
    for recipient, line in zip(recipient_order, lines[1:]):
        fields = [
            field.strip() for field in (line.split("\t") if tab_delimited else line.split())
        ]
        if len(fields) != len(donor_order) + 1:
            raise Refusal("Chunkcounts row width differs")
        if fields[0] != recipient:
            raise Refusal("Chunkcounts recipient order differs")
        values: dict[str, float | None] = {}
        tokens: dict[str, str] = {}
        states: dict[str, str] = {}
        reasons: list[str] = []
        for donor, token in zip(donor_order, fields[1:]):
            raw_token = token.strip()
            tokens[donor] = raw_token
            if raw_token.upper() in MISSING_TOKENS:
                values[donor] = None
                states[donor] = "MISSING"
                reasons.append(f"MISSING_DONOR:{donor}")
                missing_value_count += 1
                continue
            try:
                number = float(raw_token)
            except ValueError as exc:
                raise Refusal(f"Chunkcounts value is not numeric: {donor}") from exc
            if number < 0.0:
                raise Refusal(f"Chunkcounts value is negative: {donor}")
            if not math.isfinite(number):
                values[donor] = number
                states[donor] = "NONFINITE"
                reasons.append(f"NONFINITE_VALUE:{donor}")
                nonfinite_value_count += 1
                continue
            values[donor] = number
            states[donor] = "OK"
        row_sum: float | None = None
        status = "ABSTAINED"
        if not reasons:
            total = math.fsum(values[donor] for donor in donor_order)
            if not math.isfinite(total):
                reasons.append("ROW_SUM_NOT_FINITE")
            elif total <= 0.0:
                row_sum = total
                reasons.append("ROW_SUM_NOT_POSITIVE")
            else:
                row_sum = total
                status = "OK"
        rows.append(
            {
                "recipient": recipient,
                "values": values,
                "tokens": tokens,
                "states": states,
                "status": status,
                "reasons": reasons,
                "sum": row_sum,
            }
        )
        row_statuses.append(status)
        row_reasons.append(reasons)
        row_sums.append(row_sum)
    return {
        "header": header,
        "shape": [len(rows), len(donor_order)],
        "rows": rows,
        "row_sums": row_sums,
        "row_status": row_statuses,
        "row_reasons": row_reasons,
        "min_row_sum": min((value for value in row_sums if value is not None), default=None),
        "max_row_sum": max((value for value in row_sums if value is not None), default=None),
        "zero_row_sum_count": sum(value == 0.0 for value in row_sums if value is not None),
        "missing_value_count": missing_value_count,
        "nonfinite_value_count": nonfinite_value_count,
    }


def _emprobs(
    text: str,
    recipients: Sequence[str],
    ne: float,
    mu: float,
) -> dict[str, Any]:
    values, raw = official._parse_emprob(text, recipients, ne, mu)
    lines = text.splitlines()
    headers = [line[len("EMPAR for ") :] for line in lines[0::2]]
    if headers != list(recipients):
        raise Refusal("Official EMprobs recipient order differs")
    if list(values) != list(recipients):
        raise Refusal("Official EMprobs parsed recipient order differs")
    return {
        "header_order": headers,
        "line_count": len(lines),
        "values": values,
        "raw": raw,
    }


def _vector_metric(
    norm: Mapping[str, Any],
    donors: Sequence[str],
    kind: str,
    removed_donor: str | None,
    removed_raw: float | None,
    removed_share: float | None,
    raw_tokens: Mapping[str, str],
    raw_states: Mapping[str, str],
) -> dict[str, Any]:
    donor_order = list(donors)
    record: dict[str, Any] = {
        "vector_kind": kind,
        "required_donor_count": len(donor_order),
        "donor_ids": donor_order,
        "status": norm["status"],
        "reasons": list(norm["reasons"]),
        "total": norm.get("total"),
        "shares": dict(norm.get("shares", {})),
        "raw_counts": {donor: raw_tokens[donor] for donor in donor_order},
        "raw_states": {donor: raw_states[donor] for donor in donor_order},
        "removed_donor": removed_donor,
        "removed_donor_raw": removed_raw,
        "removed_donor_share": removed_share,
        "top1": None,
        "top3": None,
        "top1_margin": None,
        "top1_second_share": None,
    }
    if norm["status"] == "OK":
        summary = _top_summary(record["shares"], donors)
        record.update(summary)
    return record


def _condition(
    command: Mapping[str, Any],
    recipient: str,
    row: Mapping[str, Any],
    target_coverage: Any,
    common_donors: Sequence[str],
    removed_donor: str | None,
) -> dict[str, Any]:
    coverage = target_coverage is True
    raw = row["values"]
    raw_tokens = row["tokens"]
    raw_states = row["states"]
    common_tokens = {donor: raw_tokens[donor] for donor in common_donors}
    common_states = {donor: raw_states[donor] for donor in common_donors}
    if not coverage:
        norm = _abstain(["TARGET_COVERAGE_BELOW_50"])
        native = _vector_metric(
            norm,
            command["donors"],
            "native",
            removed_donor,
            None,
            None,
            raw_tokens,
            raw_states,
        )
        common = _vector_metric(
            norm,
            common_donors,
            "common23",
            removed_donor,
            None,
            None,
            common_tokens,
            common_states,
        )
    else:
        native_norm = _normalize(raw, command["donors"])
        common_norm = _normalize(raw, common_donors)
        removed_raw = None
        removed_share = None
        if removed_donor is not None and removed_donor in raw:
            value = raw[removed_donor]
            if isinstance(value, (int, float)) and not isinstance(value, bool):
                number = float(value)
                if math.isfinite(number) and number >= 0.0:
                    removed_raw = number
                    if native_norm["status"] == "OK":
                        removed_share = number / native_norm["total"]
        native = _vector_metric(
            native_norm,
            command["donors"],
            "native",
            removed_donor,
            removed_raw,
            removed_share,
            raw_tokens,
            raw_states,
        )
        common = _vector_metric(
            common_norm,
            common_donors,
            "common23",
            removed_donor,
            removed_raw,
            removed_share,
            common_tokens,
            common_states,
        )
    return {
        "window": command["window"],
        "panel": command["panel"],
        "density": command["density"],
        "ne": command["ne"],
        "mu": command["mu"],
        "ne_text": command["ne_text"],
        "mu_text": command["mu_text"],
        "recipient": recipient,
        "combination_id": command["combination_id"],
        "target_coverage_eligible": coverage,
        "native": native,
        "common23": common,
    }


def _callability(pilot_root: Path, window: str, density: str, panel: str) -> dict[str, bool]:
    path = pilot_root / "inputs" / window / density / f"{panel}.callability.tsv"
    sp._assert_real_file(path, "target callability")
    lines = path.read_text().splitlines()
    if not lines or lines[0] != "sample\tobserved\ttotal\teligible":
        raise Refusal(f"Target callability header differs: {path}")
    rows = [line.split("\t") for line in lines[1:]]
    if [row[0] for row in rows] != list(sp.EXPECTED_RECIPIENTS):
        raise Refusal(f"Target callability recipient order differs: {path}")
    result: dict[str, bool] = {}
    for row in rows:
        if len(row) != 4 or row[3] not in ("true", "false"):
            raise Refusal(f"Target callability row is malformed: {path}")
        try:
            observed = int(row[1])
            total = int(row[2])
        except ValueError as exc:
            raise Refusal(f"Target callability count is not numeric: {path}") from exc
        if total <= 0 or observed < 0 or observed > total:
            raise Refusal(f"Target callability count is invalid: {path}")
        eligible = observed * 2 >= total
        expected_flag = "true" if eligible else "false"
        if row[3] != expected_flag:
            raise Refusal(f"Target callability eligibility flag differs: {path}")
        result[row[0]] = eligible
    if set(result) != set(sp.EXPECTED_RECIPIENTS):
        raise Refusal(f"Target callability recipient set differs: {path}")
    return result


def _donor_plan(commands: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    lr24 = None
    lr23 = None
    for command in commands:
        if command["panel"] == "lr24":
            donors = list(command["donors"])
            if lr24 is None:
                lr24 = donors
            elif lr24 != donors:
                raise Refusal("LR24 donor order differs between commands")
        elif command["panel"] == "lr23_transfer":
            donors = list(command["donors"])
            if lr23 is None:
                lr23 = donors
            elif lr23 != donors:
                raise Refusal("LR23 donor order differs between commands")
    if lr24 is None or lr23 is None:
        raise Refusal("Both donor panels are missing")
    common = [donor for donor in lr24 if donor != REMOVED_DONOR]
    if len(lr24) != 24 or len(lr23) != 23 or len(common) != 23:
        raise Refusal("Frozen donor-panel dimensions differ")
    if lr23 != common:
        raise Refusal("LR23 donors are not the exact common-23 order")
    if set(lr24) - set(lr23) != {REMOVED_DONOR} or set(lr23) - set(lr24):
        raise Refusal("Frozen donor-panel difference differs from ABD_0339")
    return {
        "lr24": lr24,
        "lr23_transfer": lr23,
        "common23": common,
        "removed_donor": REMOVED_DONOR,
    }


def _verify_run_status(
    status: Mapping[str, Any],
    command: Mapping[str, Any],
    chunk_sha: str,
    em_sha: str,
    *,
    batch: bool,
) -> None:
    required = "batch" if batch else "first"
    if status.get("status") != "COMPLETE":
        raise Refusal(f"{required} run status is not COMPLETE")
    if status.get("combination_id") != command["combination_id"]:
        raise Refusal(f"{required} run combination differs")
    if status.get("argv_sha256") != command["argv_sha256"]:
        raise Refusal(f"{required} run argv hash differs")
    if status.get("time_argv_sha256") != command["time_argv_sha256"]:
        raise Refusal(f"{required} run time argv hash differs")
    if status.get("chunkcounts_sha256") != chunk_sha:
        raise Refusal(f"{required} run chunkcounts hash differs")
    if status.get("exit") != 0 or status.get("timed_out") is not False:
        raise Refusal(f"{required} run did not exit cleanly")
    if status.get("stop_reason") is not None or status.get("cp_invoked") is not True:
        raise Refusal(f"{required} run invocation differs")
    if status.get("single_core") is not True:
        raise Refusal(f"{required} run was not single-core")
    if status.get("timeout_seconds") != float(official.JOB_TIMEOUT_SECONDS):
        raise Refusal(f"{required} run timeout differs")
    if status.get("stderr_sha256") is None or status.get("stdout_sha256") is None:
        raise Refusal(f"{required} run log hashes are missing")
    stdout_log = status.get("stdout_log") or {}
    if stdout_log.get("exit_status") != 0 or stdout_log.get("em_runs") != 0:
        raise Refusal(f"{required} run stdout contract differs")
    resources = status.get("resources") or {}
    if resources.get("exit_status") != 0:
        raise Refusal(f"{required} run GNU time exit status differs")
    if batch:
        if status.get("emprobs_sha256") != em_sha:
            raise Refusal("batch run EMprobs hash differs")
        if status.get("batch_manifest_sha256") is None:
            raise Refusal("batch run lacks the batch-manifest binding")
        if status.get("source_argv_sha256") != command.get("source_argv_sha256"):
            raise Refusal("batch run source argv hash differs")
        if status.get("output_relocated") is not True:
            raise Refusal("batch run output relocation marker differs")


def _is_sha256_text(value: Any) -> bool:
    return (
        isinstance(value, str)
        and len(value) == 64
        and all(character in "0123456789abcdef" for character in value)
    )


def _verify_readback_output_files(
    readback: Mapping[str, Any],
    probe_dir: Path,
    readback_name: str,
) -> list[dict[str, Any]]:
    outputs = readback.get("outputs")
    if not isinstance(outputs, list) or not outputs:
        raise Refusal("first readback has no frozen outputs list")
    seen: set[str] = set()
    verified: list[dict[str, Any]] = []
    for item in outputs:
        if not isinstance(item, Mapping):
            raise Refusal("first readback output entry is not an object")
        name = item.get("name")
        expected_bytes = item.get("bytes")
        expected_sha = item.get("sha256")
        if (
            not isinstance(name, str)
            or not name
            or name in {".", ".."}
            or Path(name).name != name
            or "/" in name
            or "\\" in name
            or "\x00" in name
        ):
            raise Refusal("first readback output name escapes the probe directory")
        if name == readback_name:
            raise Refusal("first readback outputs list contains the readback itself")
        if name in seen:
            raise Refusal(f"first readback output is duplicated: {name}")
        if (
            isinstance(expected_bytes, bool)
            or not isinstance(expected_bytes, int)
            or expected_bytes < 0
        ):
            raise Refusal(f"first readback output byte count is invalid: {name}")
        if not _is_sha256_text(expected_sha):
            raise Refusal(f"first readback output hash is invalid: {name}")
        path = probe_dir / name
        if path.parent != probe_dir or path.is_symlink():
            raise Refusal(f"first readback output escapes the probe directory: {name}")
        sp._assert_real_file(path, f"first readback output {name}")
        actual_bytes = path.stat().st_size
        actual_sha = si.sha256_file(path)
        if actual_bytes != expected_bytes:
            raise Refusal(f"first readback output byte count changed: {name}")
        if actual_sha != expected_sha:
            raise Refusal(f"first readback output hash changed: {name}")
        seen.add(name)
        verified.append(
            {"name": name, "bytes": actual_bytes, "sha256": actual_sha}
        )
    try:
        actual_names = {path.name for path in probe_dir.iterdir()}
    except OSError as exc:
        raise Refusal(f"first probe directory cannot be listed: {probe_dir}") from exc
    expected_names = seen | {readback_name}
    if actual_names != expected_names:
        unexpected = sorted(actual_names - expected_names)
        missing = sorted(expected_names - actual_names)
        raise Refusal(
            "first probe files differ from the frozen readback outputs; "
            f"unexpected={unexpected}; missing={missing}"
        )
    return verified


def _verify_first_probe(context: Mapping[str, Any]) -> dict[str, Any]:
    pilot_root = Path(context["pilot_root"])
    first = context["first_command"]
    probe_dir = Path(first["probe_dir"])
    status_path = Path(first["status_path"])
    chunk_path = Path(first["chunkcounts_path"])
    em_path = Path(first["emprob_path"])
    probes = pilot_root / "probes"
    sp._ensure_dir(probes)
    if sorted(path.name for path in probes.iterdir()) != [probe_dir.name]:
        raise Refusal("The old pilot probes directory is not exactly the R87 first probe")
    for path, label in ((probe_dir, "first probe"), (probes, "old pilot probes")):
        if path.is_symlink() or not path.is_dir() or path.resolve() != path:
            raise Refusal(f"{label} is not a real directory: {path}")
    status_sha = _assert_hash(status_path, FIRST_STATUS_SHA, "first status")
    _assert_hash(chunk_path, FIRST_CHUNKCOUNTS_SHA, "first chunkcounts")
    _assert_hash(em_path, FIRST_EMPROBS_SHA, "first EMprobs")
    status = _json_read(status_path, "first status")
    if status.get("format") != FIRST_FORMAT:
        raise Refusal("first status format differs")
    if status.get("status") != "COMPLETE":
        raise Refusal("first status is not COMPLETE")
    if status.get("exit") != 0 or status.get("timed_out") is not False:
        raise Refusal("first status did not exit cleanly")
    if status.get("stop_reason") is not None or status.get("cp_invoked") is not True:
        raise Refusal("first status invocation differs")
    if status.get("executed_combinations") != [first["combination_id"]]:
        raise Refusal("first status executed combinations differ")
    if status.get("remaining_combinations_not_run") != 23:
        raise Refusal("first status remaining count differs")
    if status.get("single_core") is not True or status.get("timeout_seconds") != 1800.0:
        raise Refusal("first status limits differ")
    if status.get("argv") != first["argv"] or status.get("time_argv") != first["time_argv"]:
        raise Refusal("first status argv differs")
    if status.get("cp_binary_sha256") != sp.FS_SHA:
        raise Refusal("first status CP binary hash differs")
    if (status.get("resources") or {}).get("exit_status") != 0:
        raise Refusal("first status resource exit differs")
    if (status.get("stdout_log") or {}).get("exit_status") != 0:
        raise Refusal("first status stdout exit differs")
    chunk = _chunkcounts(chunk_path.read_text(), first["donors"], first["recipients"])
    if any(state != "OK" for state in chunk["row_status"]) or any(
        value is None or value <= 0.0 for value in chunk["row_sums"]
    ):
        raise Refusal("first chunkcounts row sum is not positive")
    if chunk["shape"] != [len(first["recipients"]), len(first["donors"])]:
        raise Refusal("first chunkcounts shape differs")
    if status.get("chunkcounts", {}).get("header") != chunk["header"]:
        raise Refusal("first status chunkcounts header differs")
    if status.get("chunkcounts", {}).get("shape") != chunk["shape"]:
        raise Refusal("first status chunkcounts shape differs")
    em = _emprobs(em_path.read_text(), first["recipients"], first["ne"], first["mu"])
    _verify_run_status(status, first, FIRST_CHUNKCOUNTS_SHA, FIRST_EMPROBS_SHA, batch=False)
    readback_path = probe_dir / FIRST_READBACK_NAME
    readback_sha = _assert_hash(readback_path, FIRST_READBACK_SHA, "first readback")
    readback = _json_read(readback_path, "first readback")
    if readback.get("format") != FIRST_READBACK_FORMAT:
        raise Refusal("first readback format differs")
    if readback.get("all_checks_pass") is not True:
        raise Refusal("first readback did not pass all checks")
    checks = readback.get("checks")
    if not isinstance(checks, dict) or not checks or not all(value is True for value in checks.values()):
        raise Refusal("first readback checks are incomplete")
    if readback.get("combination_id") != first["combination_id"]:
        raise Refusal("first readback combination differs")
    if readback.get("argv_sha256") != first["argv_sha256"]:
        raise Refusal("first readback argv hash differs")
    if readback.get("time_argv_sha256") != first["time_argv_sha256"]:
        raise Refusal("first readback time argv hash differs")
    if readback.get("chunkcounts", {}).get("sha256") != FIRST_CHUNKCOUNTS_SHA:
        raise Refusal("first readback chunkcounts hash differs")
    if readback.get("emprobs", {}).get("sha256") != FIRST_EMPROBS_SHA:
        raise Refusal("first readback EMprobs hash differs")
    if readback.get("manifest", {}).get("sha256") != SOURCE_MANIFEST_SHA:
        raise Refusal("first readback manifest hash differs")
    if readback.get("runner", {}).get("sha256") != RUNNER_IMPL_SHA:
        raise Refusal("first readback runner hash differs")
    if readback.get("run_result", {}).get("status") != "COMPLETE":
        raise Refusal("first readback run result differs")
    if readback.get("probe_dir") != str(probe_dir):
        raise Refusal("first readback probe directory differs")
    verified_outputs = _verify_readback_output_files(
        readback, probe_dir, FIRST_READBACK_NAME
    )
    return {
        "combination_id": first["combination_id"],
        "probe_dir": str(probe_dir),
        "status_path": str(status_path),
        "status_sha256": status_sha,
        "chunkcounts_path": str(chunk_path),
        "chunkcounts_sha256": FIRST_CHUNKCOUNTS_SHA,
        "chunkcounts_shape": chunk["shape"],
        "chunkcounts_row_sums": chunk["row_sums"],
        "emprobs_path": str(em_path),
        "emprobs_sha256": FIRST_EMPROBS_SHA,
        "emprobs_line_count": em["line_count"],
        "readback_path": str(readback_path),
        "readback_sha256": readback_sha,
        "readback_output_count": len(verified_outputs),
        "readback_outputs": verified_outputs,
        "read_only": True,
        "rerun": False,
    }


def _load_source_context(
    pilot_root: Path = PILOT_ROOT,
    run_root: Path = RUN_DIR,
) -> dict[str, Any]:
    run_info = sp._check_run_root(run_root)
    runner_sha = si.sha256_file(RUNNER_IMPL)
    if runner_sha != RUNNER_IMPL_SHA:
        raise Refusal("R84 pilot implementation SHA-256 changed")
    payload = sp.check_pilot(pilot_root, run_root)
    manifest_path = pilot_root / "manifest.json"
    manifest_sha = _assert_hash(manifest_path, SOURCE_MANIFEST_SHA, "source manifest")
    if payload.get("manifest_sha256") != manifest_sha:
        raise Refusal("R84 manifest self-check differs")
    if si.sha256_file(sp.CP_BIN) != sp.FS_SHA:
        raise Refusal("R84 CP binary SHA-256 changed")
    if si.sha256_file(sp.TIME_BIN) != sp.TIME_SHA:
        raise Refusal("GNU time wrapper SHA-256 changed")
    manifest = payload["manifest"]
    commands = payload["commands"]
    first = payload["first_command"]
    if manifest.get("no_cp_invoked") is not True:
        raise Refusal("R84 source manifest is not the no-CP first-stage plan")
    if manifest.get("first_probe", {}).get("executed") is not False:
        raise Refusal("R84 source manifest first-probe state changed")
    if manifest.get("first_probe", {}).get("combination_id") != sp.FIRST_COMBINATION_ID:
        raise Refusal("R84 source manifest first combination differs")
    if manifest.get("commands", {}).get("authorized_combination_ids") != [sp.FIRST_COMBINATION_ID]:
        raise Refusal("R84 source manifest authorized set differs")
    if manifest.get("commands", {}).get("count") != 24 or len(commands) != 24:
        raise Refusal("R84 source manifest must contain 24 combinations")
    if first["combination_id"] != sp.FIRST_COMBINATION_ID:
        raise Refusal("R84 first command differs")
    if len({command["combination_id"] for command in commands}) != 24:
        raise Refusal("R84 commands contain duplicate combinations")
    for command in commands:
        if _argv_hash(command["argv"]) != command["argv_sha256"]:
            raise Refusal("R84 source argv hash differs")
        if _argv_hash(command["time_argv"]) != command["time_argv_sha256"]:
            raise Refusal("R84 source time argv hash differs")
    if manifest.get("execution_interface", {}).get("auto_expansion") is not False:
        raise Refusal("R84 auto-expansion flag differs")
    if manifest.get("execution_interface", {}).get("remaining_combinations_not_authorized") != 23:
        raise Refusal("R84 remaining authorization count differs")
    donor_plan = _donor_plan(commands)
    context: dict[str, Any] = {
        "run_root": str(run_root),
        "run_root_info": run_info,
        "pilot_root": str(pilot_root),
        "manifest_path": str(manifest_path),
        "manifest_sha256": manifest_sha,
        "runner_path": str(RUNNER_IMPL),
        "runner_sha256": runner_sha,
        "payload": payload,
        "manifest": manifest,
        "commands": commands,
        "first_command": first,
        "donor_plan": donor_plan,
        "counts": _expected_counts(),
    }
    context["first_probe"] = _verify_first_probe(context)
    return context


def _validate_batch_root_location(
    batch_root: Path,
    run_root: Path,
    pilot_root: Path,
    *,
    must_be_fresh: bool,
) -> Path:
    run_info = sp._check_run_root(run_root)
    batch_root = sp._abs(batch_root)
    pilot_root = sp._abs(pilot_root)
    si._assert_no_symlink_components(batch_root)
    if batch_root.parent.resolve(strict=False) != Path(run_info["path"]):
        raise Refusal(f"Batch root must be a direct child of the run root: {batch_root}")
    if batch_root.name in {"pilot_v1", "audit_v3", "coverage_v1", "inclusion_v1"}:
        raise Refusal(f"Batch root collides with a protected baseline directory: {batch_root}")
    if batch_root == pilot_root or pilot_root in batch_root.parents:
        raise Refusal(f"Batch root must not be inside the old pilot tree: {batch_root}")
    if must_be_fresh:
        if batch_root.exists() or batch_root.is_symlink():
            raise FileExistsError(batch_root)
    else:
        sp._ensure_dir(batch_root)
    return batch_root


def _validate_fresh_batch_root(
    batch_root: Path,
    run_root: Path,
    pilot_root: Path,
) -> Path:
    return _validate_batch_root_location(
        batch_root, run_root, pilot_root, must_be_fresh=True
    )


def _relocate_command(
    source: Mapping[str, Any],
    batch_root: Path,
    batch_index: int,
) -> dict[str, Any]:
    source_argv = list(source["argv"])
    if len(source_argv) != 25 or source_argv[23] != "-o":
        raise Refusal("Source command does not have the frozen 25-token shape")
    if source_argv[24] != source["prefix"]:
        raise Refusal("Source command output prefix differs")
    source_probe = Path(source["probe_dir"])
    if source_probe.name != Path(source["prefix"]).parent.name:
        raise Refusal("Source command probe name differs")
    probe_dir = batch_root / "probes" / source_probe.name
    prefix = probe_dir / "run"
    argv = list(source_argv)
    argv[24] = str(prefix)
    if argv[:24] != source_argv[:24]:
        raise Refusal("Batch command changed more than the output prefix")
    official._validate_argv_contract(argv)
    if argv[4] != source["config_path"] or argv[18] != source["phase_path"]:
        raise Refusal("Batch command config/phase path differs")
    if argv[20] != source["ids_path"] or argv[22] != source["rec_path"]:
        raise Refusal("Batch command IDs/rec path differs")
    time_argv = [str(sp.TIME_BIN), "-v", *argv]
    result = dict(source)
    result.update(
        {
            "batch_index": batch_index,
            "source_index": source["index"],
            "source_argv_sha256": source["argv_sha256"],
            "source_time_argv_sha256": source["time_argv_sha256"],
            "source_probe_dir": source["probe_dir"],
            "argv": argv,
            "argv_sha256": _argv_hash(argv),
            "time_argv": time_argv,
            "time_argv_sha256": _argv_hash(time_argv),
            "command": shlex.join(time_argv),
            "probe_dir": str(probe_dir),
            "prefix": str(prefix),
            "stdout_path": str(probe_dir / "stdout.log"),
            "stderr_path": str(probe_dir / "stderr.log"),
            "status_path": str(probe_dir / "status.json"),
            "chunkcounts_path": str(Path(str(prefix) + ".chunkcounts.out")),
            "emprob_path": str(Path(str(prefix) + ".EMprobs.out")),
            "output_relocated": True,
            "same_except_output_prefix": True,
        }
    )
    return result


def _build_batch_plan(
    context: Mapping[str, Any],
    batch_root: Path,
) -> list[dict[str, Any]]:
    source_commands = context["commands"]
    if [command["combination_id"] for command in source_commands] == []:
        raise Refusal("No source commands")
    if source_commands[0]["combination_id"] != context["first_command"]["combination_id"]:
        raise Refusal("First source command is not first")
    commands = [
        _relocate_command(command, batch_root, batch_index)
        for batch_index, command in enumerate(source_commands[1:], start=1)
    ]
    if len(commands) != 23:
        raise Refusal("Remaining batch must contain exactly 23 commands")
    if len({command["combination_id"] for command in commands}) != 23:
        raise Refusal("Remaining batch contains duplicate combinations")
    if len({command["probe_dir"] for command in commands}) != 23:
        raise Refusal("Remaining batch contains duplicate probe paths")
    if any(command["combination_id"] == sp.FIRST_COMBINATION_ID for command in commands):
        raise Refusal("Remaining batch must not rerun the first combination")
    if set(command["combination_id"] for command in commands) != {
        command["combination_id"] for command in source_commands[1:]
    }:
        raise Refusal("Remaining batch combination set differs from the source plan")
    for command in commands:
        probe = Path(command["probe_dir"])
        if probe.parent != batch_root / "probes":
            raise Refusal("Remaining batch probe is outside the fresh batch root")
    return commands


def _batch_manifest(
    context: Mapping[str, Any],
    commands: Sequence[Mapping[str, Any]],
    batch_root: Path,
) -> dict[str, Any]:
    counts = context["counts"]
    if counts["base_commands"] != 24 or counts["remaining_executed"] != 23:
        raise Refusal("Planned command count differs from the frozen 24-combination plan")
    all_ids = [command["combination_id"] for command in context["commands"]]
    first = context["first_probe"]
    manifest = {
        "format": BATCH_FORMAT,
        "batch_root": str(batch_root),
        "batch_script": _batch_script_entry(),
        "source": {
            "plan": context["manifest"].get("plan"),
            "addendum": context["manifest"].get("addendum"),
            "audit_v3": context["manifest"].get("audit_v3"),
            "manifest": {
                "path": context["manifest_path"],
                "sha256": context["manifest_sha256"],
                "mutated": False,
                "first_probe_executed_in_source_manifest": False,
            },
            "implementation": {
                "path": context["runner_path"],
                "sha256": context["runner_sha256"],
            },
            "cp_binary": {
                "path": str(sp.CP_BIN),
                "sha256": sp.FS_SHA,
            },
            "time_wrapper": {
                "path": str(sp.TIME_BIN),
                "sha256": sp.TIME_SHA,
            },
        },
        "first_probe": {
            **first,
            "source_manifest_authorization": [sp.FIRST_COMBINATION_ID],
            "rerun": False,
        },
        "authorization": {
            "batch_label": "R88 remaining-23 batch",
            "source_plan_scope": "R84 first probe only; remaining 23 were not authorized by the source manifest",
            "source_manifest_authorized_combination_ids": [sp.FIRST_COMBINATION_ID],
            "new_batch_authorized_combination_ids": [command["combination_id"] for command in commands],
            "new_batch_excluded_combination_ids": [sp.FIRST_COMBINATION_ID],
            "old_manifest_mutated": False,
            "old_first_probe_stop_retained": True,
            "first_combination_rerun": False,
            "auto_expansion": False,
            "requires_explicit_execute_flag": True,
        },
        "all_combination_ids": all_ids,
        "full_combination_count": 24,
        "remaining_combination_count": 23,
        "counts": counts,
        "r84_manifest_simplified_counts_not_reused": {
            "donor_panel_pair_count": 66,
            "density_pair_count": 44,
            "fixed_parameter_pair_count": 66,
            "note": "The new batch recomputes full matched-contrast denominators; it does not use these coverage-only counts.",
        },
        "execution": {
            "interface": "run-remaining --execute",
            "serial": True,
            "single_core": True,
            "memory_limit_bytes": 4 * 1024**3,
            "timeout_seconds": float(official.JOB_TIMEOUT_SECONDS),
            "stop_on_error": True,
            "overwrite": False,
            "follow_symlinks": False,
            "per_run_status": True,
            "first_rerun": False,
        },
        "commands": list(commands),
    }
    return manifest


def _verify_batch_manifest_script(batch_manifest: Mapping[str, Any]) -> dict[str, str]:
    expected = _batch_script_entry()
    if batch_manifest.get("batch_script") != expected:
        raise Refusal("Batch manifest batch-script SHA-256 differs from the running script")
    return expected


def _verify_command_sources(command: Mapping[str, Any]) -> None:
    for path_key, hash_key, role in (
        ("config_path", "config_sha256", "CP config"),
        ("phase_path", "phase_sha256", "CP phase"),
        ("ids_path", "ids_sha256", "CP IDs"),
        ("rec_path", "rec_sha256", "CP recombination map"),
    ):
        path = Path(command[path_key])
        sp._assert_real_file(path, role)
        if si.sha256_file(path) != command[hash_key]:
            raise Refusal(f"{role} SHA-256 changed: {path}")
    if si.sha256_file(sp.CP_BIN) != sp.FS_SHA:
        raise Refusal("CP binary SHA-256 changed")
    if si.sha256_file(sp.TIME_BIN) != sp.TIME_SHA:
        raise Refusal("GNU time wrapper SHA-256 changed")
    argv = list(command["argv"])
    official._validate_argv_contract(argv)
    if argv[4] != command["config_path"] or argv[18] != command["phase_path"]:
        raise Refusal("Batch command config/phase path differs")
    if argv[20] != command["ids_path"] or argv[22] != command["rec_path"]:
        raise Refusal("Batch command IDs/rec path differs")
    if argv[24] != command["prefix"]:
        raise Refusal("Batch command output prefix differs")
    if _argv_hash(argv) != command["argv_sha256"]:
        raise Refusal("Batch command argv hash differs")
    time_argv = [str(sp.TIME_BIN), "-v", *argv]
    if _argv_hash(time_argv) != command["time_argv_sha256"]:
        raise Refusal("Batch command time argv hash differs")


def _scan_probe(probe_dir: Path) -> tuple[list[dict[str, Any]], int]:
    files: list[dict[str, Any]] = []
    total = 0
    for path in sorted(probe_dir.iterdir()):
        if path.is_symlink():
            raise Refusal(f"Batch probe contains a symlink: {path}")
        if path.is_file():
            size = path.stat().st_size
            total += size
            files.append({"name": path.name, "bytes": size})
    return files, total


def _execute_command(
    command: Mapping[str, Any],
    batch_root: Path,
    batch_manifest_sha: str,
    source_manifest_path: str,
    source_manifest_sha: str,
    batch_script: Mapping[str, str],
) -> dict[str, Any]:
    _verify_command_sources(command)
    if _batch_script_entry() != dict(batch_script):
        raise Refusal("Batch script SHA-256 changed before command execution")
    probe_dir = Path(command["probe_dir"])
    if probe_dir.parent != batch_root / "probes":
        raise Refusal("Batch probe is outside the fresh batch root")
    if probe_dir.exists() or probe_dir.is_symlink():
        raise FileExistsError(probe_dir)
    for path in (
        Path(command["stdout_path"]),
        Path(command["stderr_path"]),
        Path(command["status_path"]),
        Path(command["chunkcounts_path"]),
        Path(command["emprob_path"]),
    ):
        if path.exists() or path.is_symlink():
            raise FileExistsError(path)
    sp._make_dir(probe_dir)
    selected = sorted(os.sched_getaffinity(0))
    if not selected:
        raise OSError("No CPU is available for the batch probe")
    selected_cpu = selected[0]
    timeout = float(official.JOB_TIMEOUT_SECONDS)
    env = os.environ.copy()
    env.update(official.THREAD_ENV)
    status_path = Path(command["status_path"])
    status: dict[str, Any] = {
        "format": BATCH_STATUS_FORMAT,
        "status": "INCOMPLETE",
        "batch_root": str(batch_root),
        "batch_manifest_path": str(batch_root / BATCH_MANIFEST_NAME),
        "batch_manifest_sha256": batch_manifest_sha,
        "source_manifest_path": source_manifest_path,
        "source_manifest_sha256": source_manifest_sha,
        "batch_script_path": batch_script["path"],
        "batch_script_sha256": batch_script["sha256"],
        "combination_id": command["combination_id"],
        "source_index": command["source_index"],
        "batch_index": command["batch_index"],
        "command": command["command"],
        "argv": command["argv"],
        "argv_sha256": command["argv_sha256"],
        "time_argv": command["time_argv"],
        "time_argv_sha256": command["time_argv_sha256"],
        "source_argv_sha256": command["source_argv_sha256"],
        "source_time_argv_sha256": command["source_time_argv_sha256"],
        "output_relocated": True,
        "same_except_output_prefix": True,
        "cp_binary": str(sp.CP_BIN),
        "cp_binary_sha256": sp.FS_SHA,
        "single_core": True,
        "selected_cpu": selected_cpu,
        "thread_env": dict(official.THREAD_ENV),
        "timeout_seconds": timeout,
        "cp_invoked": False,
        "auto_expansion": False,
        "probe_dir": str(probe_dir),
        "stdout_path": command["stdout_path"],
        "stderr_path": command["stderr_path"],
        "chunkcounts_path": command["chunkcounts_path"],
        "emprob_path": command["emprob_path"],
        "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    proc = None
    stdout_path = Path(command["stdout_path"])
    stderr_path = Path(command["stderr_path"])
    stdout_fd = os.open(
        stdout_path,
        os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
        0o600,
    )
    os.fchmod(stdout_fd, 0o600)
    try:
        stderr_fd = os.open(
            stderr_path,
            os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
            0o600,
        )
    except BaseException:
        os.close(stdout_fd)
        raise
    os.fchmod(stderr_fd, 0o600)
    failure: BaseException | None = None
    try:
        start = time.monotonic()
        deadline = start + timeout
        timed_out = False
        stop_reason = None
        try:
            proc = subprocess.Popen(
                [str(sp.TIME_BIN), "-v", *command["argv"]],
                stdout=stdout_fd,
                stderr=stderr_fd,
                cwd=str(probe_dir),
                env=env,
                preexec_fn=sp._single_core_limit,
                start_new_session=True,
            )
        except BaseException:
            if proc is not None:
                official._stop_process_group(proc)
            raise
        status["cp_invoked"] = True
        child_cwd = os.readlink(f"/proc/{proc.pid}/cwd")
        if child_cwd != str(probe_dir):
            official._stop_process_group(proc)
            raise Refusal("Batch CP child cwd differs from the fresh probe directory")
        while True:
            try:
                proc.wait(timeout=0.5)
            except subprocess.TimeoutExpired:
                pass
            if proc.returncode is not None:
                break
            if time.monotonic() >= deadline:
                stop_reason = f"batch probe timeout after {timeout:g}s"
                timed_out = True
                official._stop_process_group(proc)
                break
        status.update(
            {
                "exit": proc.returncode,
                "timed_out": timed_out,
                "stop_reason": stop_reason,
                "elapsed_wall_seconds": time.monotonic() - start,
                "stdout_sha256": si.sha256_file(stdout_path),
                "stderr_sha256": si.sha256_file(stderr_path),
            }
        )
        stdout_text = stdout_path.read_text()
        stderr_text = stderr_path.read_text()
        try:
            resources = sp._parse_resources(stderr_text)
        except Exception as exc:
            status["resource_error"] = str(exc)
            resources = None
        if resources is not None:
            status["resources"] = resources
        log = official._parse_stdout(
            stdout_text + "\n" + stderr_text,
            command["argv"],
            command["donor_count"],
            command["recipient_count"],
            command["ne"],
            command["mu"],
        )
        status["stdout_log"] = log
        chunk_path = Path(command["chunkcounts_path"])
        em_path = Path(command["emprob_path"])
        sp._assert_real_file(chunk_path, "batch chunkcounts")
        sp._assert_real_file(em_path, "batch EMprobs")
        chunk_text = chunk_path.read_text()
        em_text = em_path.read_text()
        chunk = _chunkcounts(chunk_text, command["donors"], command["recipients"])
        em = _emprobs(em_text, command["recipients"], command["ne"], command["mu"])
        status["chunkcounts"] = {
            key: value for key, value in chunk.items() if key != "rows"
        }
        status["chunkcounts_sha256"] = si.sha256_file(chunk_path)
        status["emprobs"] = em
        status["emprobs_sha256"] = si.sha256_file(em_path)
        if chunk["shape"] != [len(command["recipients"]), len(command["donors"])]:
            raise Refusal("Batch chunkcounts shape differs from the command dimensions")
        if proc.returncode != 0 or timed_out or stop_reason:
            raise Refusal(stop_reason or f"CP exited with status {proc.returncode}")
        if resources is None or resources["exit_status"] != proc.returncode:
            raise Refusal("GNU time resource exit status differs from CP exit status")
        _verify_run_status_vars = {
            "status": "COMPLETE",
            "combination_id": command["combination_id"],
            "argv_sha256": command["argv_sha256"],
            "time_argv_sha256": command["time_argv_sha256"],
            "chunkcounts_sha256": status["chunkcounts_sha256"],
            "emprobs_sha256": status["emprobs_sha256"],
            "exit": 0,
            "timed_out": False,
            "stop_reason": None,
            "cp_invoked": True,
            "single_core": True,
            "timeout_seconds": timeout,
            "stdout_log": log,
            "resources": resources,
            "source_argv_sha256": command["source_argv_sha256"],
            "output_relocated": True,
            "batch_manifest_sha256": batch_manifest_sha,
        }
        status.update(_verify_run_status_vars)
        _verify_run_status(status, command, status["chunkcounts_sha256"], status["emprobs_sha256"], batch=True)
    except BaseException as exc:
        failure = exc
        if proc is not None and proc.poll() is None:
            official._stop_process_group(proc)
        status["error"] = str(exc)
        if proc is not None:
            status["exit"] = proc.returncode
        status["status"] = "FAILED"
    finally:
        os.close(stdout_fd)
        os.close(stderr_fd)
    files, total = _scan_probe(probe_dir)
    status["output_files_before_status"] = files
    status["output_disk_bytes_before_status"] = total
    status["disk_free_bytes_after"] = shutil.disk_usage(probe_dir).free
    status["finished_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    _write_json(status_path, status)
    if failure is not None:
        raise failure
    if status["status"] != "COMPLETE":
        raise Refusal("Batch probe did not reach COMPLETE")
    return status


def _verify_batch_status(
    status: Mapping[str, Any],
    command: Mapping[str, Any],
    batch_manifest: Mapping[str, Any],
    batch_manifest_sha: str,
) -> None:
    if status.get("format") != BATCH_STATUS_FORMAT:
        raise Refusal("batch status format differs")
    if status.get("batch_root") != batch_manifest["batch_root"]:
        raise Refusal("batch status root differs")
    if status.get("batch_manifest_sha256") != batch_manifest_sha:
        raise Refusal("batch status manifest hash differs")
    if status.get("source_manifest_sha256") != SOURCE_MANIFEST_SHA:
        raise Refusal("batch status source manifest hash differs")
    batch_script = batch_manifest.get("batch_script") or {}
    if status.get("batch_script_path") != batch_script.get("path"):
        raise Refusal("batch status batch-script path differs")
    if status.get("batch_script_sha256") != batch_script.get("sha256"):
        raise Refusal("batch status batch-script hash differs")
    if status.get("batch_index") != command["batch_index"] or status.get("source_index") != command["source_index"]:
        raise Refusal("batch status command index differs")
    if status.get("probe_dir") != command["probe_dir"]:
        raise Refusal("batch status probe path differs")
    _verify_run_status(
        status,
        command,
        status.get("chunkcounts_sha256", ""),
        status.get("emprobs_sha256", ""),
        batch=True,
    )


def _validate_batch_tree(
    batch_root: Path,
    commands: Sequence[Mapping[str, Any]],
) -> None:
    probes = batch_root / "probes"
    sp._ensure_dir(probes)
    expected = {Path(command["probe_dir"]).name for command in commands}
    actual = {path.name for path in probes.iterdir()}
    if actual != expected:
        raise Refusal("Batch probes tree differs from the 23-command plan")
    for name in expected:
        path = probes / name
        if path.is_symlink() or not path.is_dir() or path.resolve() != path:
            raise Refusal(f"Batch probe is not a real directory: {path}")


def _is_removed_panel(command: Mapping[str, Any]) -> bool:
    return command["panel"] == "lr24"


def _build_conditions(
    context: Mapping[str, Any],
    commands: Sequence[Mapping[str, Any]],
    pilot_root: Path,
    batch_manifest: Mapping[str, Any],
) -> list[dict[str, Any]]:
    common_donors = context["donor_plan"]["common23"]
    coverage_by_key: dict[tuple[str, str, str], bool] = {}
    for chrom in sp.WINDOW_SPECS:
        for density in sp.DENSITIES:
            coverage_by_key[(chrom, density, "lr24")] = _callability(
                pilot_root, chrom, density, "lr24"
            )
            coverage_by_key[(chrom, density, "lr23_transfer")] = _callability(
                pilot_root, chrom, density, "lr23_transfer"
            )
    first = context["first_command"]
    conditions: list[dict[str, Any]] = []
    batch_by_id = {
        command["combination_id"]: command for command in batch_manifest["commands"]
    }
    for command in [first, *commands]:
        if command["combination_id"] == first["combination_id"]:
            if command["status_path"] != first["status_path"]:
                raise Refusal("First command status path differs")
            status = _json_read(Path(first["status_path"]), "first status")
            _verify_run_status(
                status,
                first,
                FIRST_CHUNKCOUNTS_SHA,
                FIRST_EMPROBS_SHA,
                batch=False,
            )
        else:
            batch_command = batch_by_id.get(command["combination_id"])
            if batch_command is None:
                raise Refusal("Batch command is absent from the batch manifest")
            status = _json_read(Path(batch_command["status_path"]), "batch status")
            _verify_batch_status(
                status,
                batch_command,
                batch_manifest,
                context["batch_manifest_sha256"],
            )
        chunk_path = Path(command["chunkcounts_path"])
        em_path = Path(command["emprob_path"])
        if command["combination_id"] == first["combination_id"]:
            chunk_sha = FIRST_CHUNKCOUNTS_SHA
            em_sha = FIRST_EMPROBS_SHA
        else:
            chunk_sha = status.get("chunkcounts_sha256")
            em_sha = status.get("emprobs_sha256")
            if not isinstance(chunk_sha, str) or not isinstance(em_sha, str):
                raise Refusal("Batch status lacks output hashes")
        _assert_hash(chunk_path, chunk_sha, "chunkcounts")
        _assert_hash(em_path, em_sha, "EMprobs")
        chunk = _chunkcounts(chunk_path.read_text(), command["donors"], command["recipients"])
        em = _emprobs(em_path.read_text(), command["recipients"], command["ne"], command["mu"])
        if status.get("chunkcounts", {}).get("header") is not None:
            if status["chunkcounts"]["header"] != chunk["header"]:
                raise Refusal("Run chunkcounts header differs from the status")
        if status.get("chunkcounts", {}).get("row_status") is not None:
            if status["chunkcounts"]["row_status"] != chunk["row_status"]:
                raise Refusal("Run chunkcounts row states differ from the status")
        if command["combination_id"] != first["combination_id"] and status.get("emprobs") is None:
            raise Refusal("Batch status lacks the EMPAR verification")
        panel_coverage = coverage_by_key[(command["window"], command["density"], command["panel"])]
        for recipient_index, recipient in enumerate(command["recipients"]):
            row = chunk["rows"][recipient_index]
            if row["recipient"] != recipient:
                raise Refusal("Chunkcounts row recipient differs from the command order")
            coverage = panel_coverage.get(recipient)
            conditions.append(
                _condition(
                    command,
                    recipient,
                    row,
                    coverage,
                    common_donors,
                    REMOVED_DONOR if _is_removed_panel(command) else None,
                )
            )
    if len(conditions) != 264:
        raise Refusal("Condition table must contain 264 recipient conditions")
    return conditions


def _pair_record(
    pair_id: str,
    kind: str,
    window: str,
    first: Mapping[str, Any],
    second: Mapping[str, Any],
    vector_kind: str,
) -> dict[str, Any]:
    first_vector = first[vector_kind]
    second_vector = second[vector_kind]
    reasons: list[str] = []
    for label, vector in (("first", first_vector), ("second", second_vector)):
        if vector["status"] != "OK":
            reasons.extend(f"{label}:{reason}" for reason in vector["reasons"])
    if not first["target_coverage_eligible"]:
        reasons.append("first:TARGET_COVERAGE_BELOW_50")
    if not second["target_coverage_eligible"]:
        reasons.append("second:TARGET_COVERAGE_BELOW_50")
    reasons = list(dict.fromkeys(reasons))
    status = "ABSTAINED" if reasons else "OK"
    tvd = None
    if status == "OK":
        try:
            tvd = _tvd(first_vector["shares"], second_vector["shares"])
        except Refusal as exc:
            status = "ABSTAINED"
            reasons = [str(exc)]
    return {
        "pair_id": pair_id,
        "kind": kind,
        "window": window,
        "first": {
            "panel": first["panel"],
            "density": first["density"],
            "ne_text": first["ne_text"],
            "mu_text": first["mu_text"],
            "recipient": first["recipient"],
            "combination_id": first["combination_id"],
        },
        "second": {
            "panel": second["panel"],
            "density": second["density"],
            "ne_text": second["ne_text"],
            "mu_text": second["mu_text"],
            "recipient": second["recipient"],
            "combination_id": second["combination_id"],
        },
        "vector_kind": vector_kind,
        "status": status,
        "reasons": reasons,
        "tvd": tvd,
    }


def _build_contrasts(conditions: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    by_key = {
        (c["window"], c["panel"], c["density"], c["ne_text"], c["mu_text"], c["recipient"]): c
        for c in conditions
    }
    if len(by_key) != len(conditions):
        raise Refusal("Condition key table contains duplicates")
    pairs: list[dict[str, Any]] = []
    for window in sp.WINDOW_SPECS:
        for density in sp.DENSITIES:
            for (ne, mu), ne_text, mu_text in [
                ((ne, mu), official._param_text(ne), official._param_text(mu))
                for ne, mu in sp.PARAMS
            ]:
                for recipient in sp.EXPECTED_RECIPIENTS:
                    first = by_key[(window, "lr24", density, ne_text, mu_text, recipient)]
                    second = by_key[
                        (window, "lr23_transfer", density, ne_text, mu_text, recipient)
                    ]
                    pair_id = (
                        f"donor_panel:{window}:{density}:{ne_text}:{mu_text}:{recipient}"
                    )
                    pairs.append(
                        _pair_record(pair_id, "donor_panel", window, first, second, "common23")
                    )
        for panel in sp.PANELS:
            for (ne, mu), ne_text, mu_text in [
                ((ne, mu), official._param_text(ne), official._param_text(mu))
                for ne, mu in sp.PARAMS
            ]:
                for recipient in sp.EXPECTED_RECIPIENTS:
                    first = by_key[(window, panel, "full", ne_text, mu_text, recipient)]
                    for other in ("odd", "even"):
                        second = by_key[(window, panel, other, ne_text, mu_text, recipient)]
                        pair_id = (
                            f"density:{window}:{panel}:full:{other}:{ne_text}:{mu_text}:{recipient}"
                        )
                        pairs.append(
                            _pair_record(pair_id, "density", window, first, second, "native")
                        )
        for panel in sp.PANELS:
            for density in sp.DENSITIES:
                for recipient in sp.EXPECTED_RECIPIENTS:
                    param_texts = [
                        (official._param_text(ne), official._param_text(mu))
                        for ne, mu in sp.PARAMS
                    ]
                    (ne_a, mu_a), (ne_b, mu_b) = param_texts
                    first = by_key[(window, panel, density, ne_a, mu_a, recipient)]
                    second = by_key[(window, panel, density, ne_b, mu_b, recipient)]
                    pair_id = f"parameter:{window}:{panel}:{density}:{recipient}"
                    pairs.append(
                        _pair_record(pair_id, "parameter", window, first, second, "native")
                    )
    if len(pairs) != 440:
        raise Refusal(f"Full matched contrast count differs: {len(pairs)}")
    if len({pair["pair_id"] for pair in pairs}) != len(pairs):
        raise Refusal("Contrast table contains duplicate pair ids")
    return pairs


def _summary_counts(
    conditions: Sequence[Mapping[str, Any]],
    pairs: Sequence[Mapping[str, Any]],
) -> dict[str, Any]:
    expected = _expected_counts()
    unique_targets: dict[tuple[str, str, str], bool] = {}
    for condition in conditions:
        key = (condition["window"], condition["density"], condition["recipient"])
        value = condition["target_coverage_eligible"]
        if key in unique_targets and unique_targets[key] != value:
            raise Refusal(f"Target callability differs across panels for {key}")
        unique_targets[key] = value
    pair_types: dict[str, list[Mapping[str, Any]]] = {
        "donor_panel": [],
        "density": [],
        "parameter": [],
    }
    for pair in pairs:
        pair_types[pair["kind"]].append(pair)
    counts: dict[str, Any] = {
        "denominators": {
            "base_commands": expected["base_commands"],
            "first_read_only": expected["first_read_only"],
            "remaining_executed": expected["remaining_executed"],
            "unique_target_conditions": expected["unique_target_conditions"],
            "condition_count": expected["condition_count"],
            "native_vector_count": expected["native_vector_count"],
            "common23_vector_count": expected["common23_vector_count"],
            "top1_summary_count": expected["top_summary_count"],
            "top3_summary_count": expected["top_summary_count"],
            "abd0339_mass_count": expected["abd0339_mass_count"],
            "donor_panel_pair_count": expected["donor_panel_pair_count"],
            "density_pair_count": expected["density_pair_count"],
            "fixed_parameter_pair_count": expected["fixed_parameter_pair_count"],
            "matched_pair_count": expected["matched_pair_count"],
            "native_donor_share_row_count": expected["native_donor_share_row_count"],
            "common23_donor_share_row_count": expected["common23_donor_share_row_count"],
            "donor_share_row_count": expected["donor_share_row_count"],
        },
        "observed": {
            "conditions": len(conditions),
            "target_conditions_pass": sum(value is True for value in unique_targets.values()),
            "native_vectors_valid": sum(c["native"]["status"] == "OK" for c in conditions),
            "common23_vectors_valid": sum(c["common23"]["status"] == "OK" for c in conditions),
            "top1_summaries": sum(
                c[kind]["top1"] is not None for c in conditions for kind in ("native", "common23")
            ),
            "top3_summaries": sum(
                c[kind]["top3"] is not None for c in conditions for kind in ("native", "common23")
            ),
            "abd0339_mass_reported": sum(
                c["native"]["removed_donor_raw"] is not None for c in conditions
            ),
            "native_donor_share_rows": sum(
                len(c["native"]["donor_ids"]) for c in conditions
            ),
            "common23_donor_share_rows": sum(
                len(c["common23"]["donor_ids"]) for c in conditions
            ),
            "donor_share_rows": sum(
                len(c[kind]["donor_ids"])
                for c in conditions
                for kind in ("native", "common23")
            ),
            "donor_panel_pairs": len(pair_types["donor_panel"]),
            "density_pairs": len(pair_types["density"]),
            "parameter_pairs": len(pair_types["parameter"]),
            "matched_pairs": len(pairs),
            "matched_pairs_eligible": sum(pair["status"] == "OK" for pair in pairs),
            "pairs_eligible": {
                kind: sum(pair["status"] == "OK" for pair in rows)
                for kind, rows in pair_types.items()
            },
        },
        "abstentions": {},
        "by_window": {},
        "by_recipient": {},
        "windows_pooled": False,
        "parameter_selection": False,
    }
    reason_counts: dict[str, int] = {}
    for condition in conditions:
        for kind in ("native", "common23"):
            for reason in condition[kind]["reasons"]:
                key = f"{kind}:{reason}"
                reason_counts[key] = reason_counts.get(key, 0) + 1
    for pair in pairs:
        for reason in pair["reasons"]:
            key = f"pair:{reason}"
            reason_counts[key] = reason_counts.get(key, 0) + 1
    counts["abstentions"] = dict(sorted(reason_counts.items()))
    for chrom, expected_window in expected["by_window"].items():
        window_conditions = [c for c in conditions if c["window"] == chrom]
        window_pairs = [p for p in pairs if p["window"] == chrom]
        counts["by_window"][chrom] = {
            "denominators": expected_window,
            "observed": {
                "conditions": len(window_conditions),
                "target_conditions_pass": sum(
                    value is True
                    for key, value in unique_targets.items()
                    if key[0] == chrom
                ),
                "native_vectors_valid": sum(
                    c["native"]["status"] == "OK" for c in window_conditions
                ),
                "common23_vectors_valid": sum(
                    c["common23"]["status"] == "OK" for c in window_conditions
                ),
                "top1_summaries": sum(
                    c[kind]["top1"] is not None
                    for c in window_conditions
                    for kind in ("native", "common23")
                ),
                "top3_summaries": sum(
                    c[kind]["top3"] is not None
                    for c in window_conditions
                    for kind in ("native", "common23")
                ),
                "abd0339_mass_reported": sum(
                    c["native"]["removed_donor_raw"] is not None for c in window_conditions
                ),
                "native_donor_share_rows": sum(
                    len(c["native"]["donor_ids"]) for c in window_conditions
                ),
                "common23_donor_share_rows": sum(
                    len(c["common23"]["donor_ids"]) for c in window_conditions
                ),
                "donor_share_rows": sum(
                    len(c[kind]["donor_ids"])
                    for c in window_conditions
                    for kind in ("native", "common23")
                ),
                "donor_panel_pairs": sum(p["kind"] == "donor_panel" for p in window_pairs),
                "density_pairs": sum(p["kind"] == "density" for p in window_pairs),
                "parameter_pairs": sum(p["kind"] == "parameter" for p in window_pairs),
                "matched_pairs": len(window_pairs),
                "matched_pairs_eligible": sum(
                    p["status"] == "OK" for p in window_pairs
                ),
                "pairs_eligible": {
                    kind: sum(
                        p["status"] == "OK" for p in window_pairs if p["kind"] == kind
                    )
                    for kind in ("donor_panel", "density", "parameter")
                },
            },
        }
    for recipient, expected_recipient in expected["by_recipient"].items():
        recipient_conditions = [c for c in conditions if c["recipient"] == recipient]
        recipient_pairs = [p for p in pairs if p["first"]["recipient"] == recipient]
        counts["by_recipient"][recipient] = {
            "denominators": expected_recipient,
            "observed": {
                "conditions": len(recipient_conditions),
                "target_conditions_pass": sum(
                    value is True
                    for key, value in unique_targets.items()
                    if key[2] == recipient
                ),
                "native_vectors_valid": sum(
                    c["native"]["status"] == "OK" for c in recipient_conditions
                ),
                "common23_vectors_valid": sum(
                    c["common23"]["status"] == "OK" for c in recipient_conditions
                ),
                "top1_summaries": sum(
                    c[kind]["top1"] is not None
                    for c in recipient_conditions
                    for kind in ("native", "common23")
                ),
                "top3_summaries": sum(
                    c[kind]["top3"] is not None
                    for c in recipient_conditions
                    for kind in ("native", "common23")
                ),
                "abd0339_mass_reported": sum(
                    c["native"]["removed_donor_raw"] is not None
                    for c in recipient_conditions
                ),
                "native_donor_share_rows": sum(
                    len(c["native"]["donor_ids"]) for c in recipient_conditions
                ),
                "common23_donor_share_rows": sum(
                    len(c["common23"]["donor_ids"]) for c in recipient_conditions
                ),
                "donor_share_rows": sum(
                    len(c[kind]["donor_ids"])
                    for c in recipient_conditions
                    for kind in ("native", "common23")
                ),
                "donor_panel_pairs": sum(
                    p["kind"] == "donor_panel" for p in recipient_pairs
                ),
                "density_pairs": sum(p["kind"] == "density" for p in recipient_pairs),
                "parameter_pairs": sum(p["kind"] == "parameter" for p in recipient_pairs),
                "matched_pairs": len(recipient_pairs),
                "matched_pairs_eligible": sum(
                    p["status"] == "OK" for p in recipient_pairs
                ),
                "pairs_eligible": {
                    kind: sum(
                        p["status"] == "OK" for p in recipient_pairs if p["kind"] == kind
                    )
                    for kind in ("donor_panel", "density", "parameter")
                },
            },
        }
    return counts


def _format_list(values: Sequence[Any]) -> str:
    return ";".join(str(value) for value in values)


def _format_number(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, float):
        return format(value, ".17g")
    return str(value)


def _vector_rows(conditions: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for condition in conditions:
        for kind in ("native", "common23"):
            vector = condition[kind]
            top1 = vector["top1"] or {}
            top3 = vector["top3"] or {}
            rows.append(
                {
                    "window": condition["window"],
                    "panel": condition["panel"],
                    "density": condition["density"],
                    "ne": condition["ne_text"],
                    "mu": condition["mu_text"],
                    "recipient": condition["recipient"],
                    "combination_id": condition["combination_id"],
                    "vector_kind": kind,
                    "required_donor_count": vector["required_donor_count"],
                    "target_coverage_eligible": condition["target_coverage_eligible"],
                    "status": vector["status"],
                    "reasons": _format_list(vector["reasons"]),
                    "total": _format_number(vector["total"]),
                    "removed_donor": vector["removed_donor"] or "",
                    "removed_donor_raw": _format_number(vector["removed_donor_raw"]),
                    "removed_donor_share": _format_number(vector["removed_donor_share"]),
                    "top1_ids": _format_list(top1.get("donor_ids", [])),
                    "top1_shares": _format_list(
                        [_format_number(value) for value in top1.get("shares", [])]
                    ),
                    "top1_tied": _format_number(bool(vector["top1"] and top1.get("tied"))),
                    "top1_margin": _format_number(vector["top1_margin"]),
                    "top1_second_share": _format_number(vector["top1_second_share"]),
                    "top3_ids": _format_list(top3.get("donor_ids", [])),
                    "top3_shares": _format_list(
                        [_format_number(value) for value in top3.get("shares", [])]
                    ),
                    "top3_tied": _format_number(bool(vector["top3"] and top3.get("tied"))),
                    "top3_cutoff_share": _format_number(top3.get("cutoff_share")),
                }
            )
    return rows


def _donor_rows(conditions: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for condition in conditions:
        for kind in ("native", "common23"):
            vector = condition[kind]
            shares = vector["shares"] if vector["status"] == "OK" else {}
            for donor in vector["donor_ids"]:
                rows.append(
                    {
                        "window": condition["window"],
                        "panel": condition["panel"],
                        "density": condition["density"],
                        "ne": condition["ne_text"],
                        "mu": condition["mu_text"],
                        "recipient": condition["recipient"],
                        "combination_id": condition["combination_id"],
                        "vector_kind": kind,
                        "target_coverage_eligible": condition["target_coverage_eligible"],
                        "vector_status": vector["status"],
                        "vector_reasons": _format_list(vector["reasons"]),
                        "vector_total": _format_number(vector["total"]),
                        "donor_id": donor,
                        "raw_count": vector["raw_counts"][donor],
                        "raw_state": vector["raw_states"][donor],
                        "normalized_share": _format_number(shares.get(donor)),
                    }
                )
    return rows


def _contrast_rows(pairs: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for pair in pairs:
        first = pair["first"]
        second = pair["second"]
        rows.append(
            {
                "pair_id": pair["pair_id"],
                "kind": pair["kind"],
                "window": pair["window"],
                "first_panel": first["panel"],
                "first_density": first["density"],
                "first_ne": first["ne_text"],
                "first_mu": first["mu_text"],
                "second_panel": second["panel"],
                "second_density": second["density"],
                "second_ne": second["ne_text"],
                "second_mu": second["mu_text"],
                "recipient": first["recipient"],
                "vector_kind": pair["vector_kind"],
                "condition_a": first["combination_id"],
                "condition_b": second["combination_id"],
                "status": pair["status"],
                "reasons": _format_list(pair["reasons"]),
                "tvd": _format_number(pair["tvd"]),
            }
        )
    return rows


def _tsv_text(columns: Sequence[str], rows: Sequence[Mapping[str, Any]]) -> str:
    lines = ["\t".join(columns)]
    for row in rows:
        lines.append("\t".join(str(row.get(column, "")) for column in columns))
    return "\n".join(lines) + "\n"


def _readme_text(summary: Mapping[str, Any]) -> str:
    return (
        "# Wheat CP stability remaining-23 batch metrics\n\n"
        "This directory is the new R88 batch output. The R84/R87 pilot_v1 tree and\n"
        "its first probe are read-only inputs; the old manifest is not modified.\n\n"
        "Metrics are conditional on the frozen target-callability gate and on\n"
        "valid, nonnegative, positive-sum donor rows. Structural or identity\n"
        "mismatches, including a wrong row width, and negative values are hard\n"
        "refusals. Within a well-formed tab-delimited row, a blank or NA cell,\n"
        "nonfinite value, zero sum, or target-ineligible vector is retained as an\n"
        "explicit abstention and excluded from paired TVD. No donor value is\n"
        "zero-filled, clipped, imputed, or given a pseudocount.\n\n"
        "For every condition both the panel-native normalized vector and the\n"
        "common-23 normalized vector are reported. For the LR24 panel the raw\n"
        "ABD_0339 count and its share of the 24-donor total are reported separately.\n"
        "The common-23 vector excludes ABD_0339 from both numerator and denominator.\n"
        "donor_metrics.tsv lists every recipient and every donor in both vector\n"
        "kinds with the donor ID, retained raw count, raw state, normalized share,\n"
        "vector total, and vector status. Missing cells remain missing; no value is\n"
        "invented. Invalid vectors retain their raw cells and leave shares empty.\n\n"
        "TVD is the half sum of absolute share differences on identical donor\n"
        "support. Top-1 and top-3 list every donor tied at the cutoff within\n"
        "1e-12 absolute share difference. The top-1 margin is the unrounded\n"
        "first-minus-second share gap, or zero when the top-1 share is tied.\n\n"
        "Donor-panel comparisons use common-23 vectors. Full-versus-odd and\n"
        "full-versus-even density pairs are within the same panel/recipient/\n"
        "window/parameter. The two fixed-parameter cells are paired within the\n"
        "same panel/recipient/window/density. Odd and even are not independent\n"
        "replicates. chr1A and chr1D are reported separately and are not pooled.\n"
        "No parameter is selected, ranked, or declared best.\n\n"
        "The batch denominators are computed from the complete matched-pair plan:\n"
        f"donor-panel={summary['counts']['denominators']['donor_panel_pair_count']}, "
        f"density={summary['counts']['denominators']['density_pair_count']}, "
        f"parameter={summary['counts']['denominators']['fixed_parameter_pair_count']}, "
        f"total={summary['counts']['denominators']['matched_pair_count']}.\n"
    )


def _write_summary_files(
    batch_root: Path,
    conditions: Sequence[Mapping[str, Any]],
    pairs: Sequence[Mapping[str, Any]],
    summary: Mapping[str, Any],
) -> None:
    for name in (
        BATCH_SUMMARY_NAME,
        BATCH_VECTOR_TSV,
        BATCH_DONOR_TSV,
        BATCH_CONTRAST_TSV,
        BATCH_README,
    ):
        path = batch_root / name
        if path.exists() or path.is_symlink():
            raise FileExistsError(path)
    vector_rows = _vector_rows(conditions)
    donor_rows = _donor_rows(conditions)
    contrast_rows = _contrast_rows(pairs)
    vector_columns = [
        "window",
        "panel",
        "density",
        "ne",
        "mu",
        "recipient",
        "combination_id",
        "vector_kind",
        "required_donor_count",
        "target_coverage_eligible",
        "status",
        "reasons",
        "total",
        "removed_donor",
        "removed_donor_raw",
        "removed_donor_share",
        "top1_ids",
        "top1_shares",
        "top1_tied",
        "top1_margin",
        "top1_second_share",
        "top3_ids",
        "top3_shares",
        "top3_tied",
        "top3_cutoff_share",
    ]
    contrast_columns = [
        "pair_id",
        "kind",
        "window",
        "first_panel",
        "first_density",
        "first_ne",
        "first_mu",
        "second_panel",
        "second_density",
        "second_ne",
        "second_mu",
        "recipient",
        "vector_kind",
        "condition_a",
        "condition_b",
        "status",
        "reasons",
        "tvd",
    ]
    donor_columns = [
        "window",
        "panel",
        "density",
        "ne",
        "mu",
        "recipient",
        "combination_id",
        "vector_kind",
        "target_coverage_eligible",
        "vector_status",
        "vector_reasons",
        "vector_total",
        "donor_id",
        "raw_count",
        "raw_state",
        "normalized_share",
    ]
    sp._write_exclusive(batch_root / BATCH_VECTOR_TSV, _tsv_text(vector_columns, vector_rows))
    sp._write_exclusive(batch_root / BATCH_DONOR_TSV, _tsv_text(donor_columns, donor_rows))
    sp._write_exclusive(batch_root / BATCH_CONTRAST_TSV, _tsv_text(contrast_columns, contrast_rows))
    sp._write_exclusive(batch_root / BATCH_README, _readme_text(summary))
    _write_json(batch_root / BATCH_SUMMARY_NAME, summary)


def _summarize_batch(
    context: Mapping[str, Any],
    batch_root: Path,
) -> dict[str, Any]:
    batch_manifest_path = batch_root / BATCH_MANIFEST_NAME
    sp._assert_real_file(batch_manifest_path, "batch manifest")
    batch_manifest = _json_read(batch_manifest_path, "batch manifest")
    if batch_manifest.get("format") != BATCH_FORMAT:
        raise Refusal("Batch manifest format differs")
    if batch_manifest.get("batch_root") != str(batch_root):
        raise Refusal("Batch manifest root differs")
    batch_script = _verify_batch_manifest_script(batch_manifest)
    if batch_manifest.get("source", {}).get("manifest", {}).get("sha256") != SOURCE_MANIFEST_SHA:
        raise Refusal("Batch manifest source manifest hash differs")
    batch_manifest_sha = si.sha256_file(batch_manifest_path)
    expected_commands = _build_batch_plan(context, batch_root)
    if batch_manifest.get("commands") != expected_commands:
        raise Refusal("Batch manifest commands differ from the verified remaining-23 plan")
    if batch_manifest.get("counts") != context["counts"]:
        raise Refusal("Batch manifest denominators differ from the frozen plan")
    if batch_manifest.get("full_combination_count") != 24:
        raise Refusal("Batch manifest full-combination count differs")
    if batch_manifest.get("remaining_combination_count") != 23:
        raise Refusal("Batch manifest remaining-combination count differs")
    if batch_manifest.get("all_combination_ids") != [
        command["combination_id"] for command in context["commands"]
    ]:
        raise Refusal("Batch manifest complete combination list differs")
    authorization = batch_manifest.get("authorization") or {}
    if authorization.get("source_manifest_authorized_combination_ids") != [
        sp.FIRST_COMBINATION_ID
    ]:
        raise Refusal("Batch manifest source authorization differs")
    if authorization.get("new_batch_authorized_combination_ids") != [
        command["combination_id"] for command in expected_commands
    ]:
        raise Refusal("Batch manifest new-batch scope differs")
    if authorization.get("old_manifest_mutated") is not False:
        raise Refusal("Batch manifest old-manifest mutation marker differs")
    if authorization.get("first_combination_rerun") is not False:
        raise Refusal("Batch manifest first-rerun marker differs")
    if authorization.get("auto_expansion") is not False:
        raise Refusal("Batch manifest auto-expansion marker differs")
    if batch_manifest.get("first_probe", {}).get("rerun") is not False:
        raise Refusal("Batch manifest first-probe rerun marker differs")
    batch_manifest_with_sha = dict(batch_manifest)
    _validate_batch_tree(batch_root, expected_commands)
    all_commands = [context["first_command"], *expected_commands]
    context_with_manifest = dict(context)
    context_with_manifest["batch_manifest_sha256"] = batch_manifest_sha
    conditions = _build_conditions(context_with_manifest, expected_commands, Path(context["pilot_root"]), batch_manifest_with_sha)
    pairs = _build_contrasts(conditions)
    counts = _summary_counts(conditions, pairs)
    summary = {
        "format": BATCH_SUMMARY_FORMAT,
        "batch_root": str(batch_root),
        "batch_manifest": {
            "path": str(batch_manifest_path),
            "sha256": batch_manifest_sha,
        },
        "batch_script": batch_script,
        "source_manifest": {
            "path": context["manifest_path"],
            "sha256": context["manifest_sha256"],
        },
        "first_probe": context["first_probe"],
        "combination_ids": [command["combination_id"] for command in all_commands],
        "counts": counts,
        "metric_definitions": {
            "normalization": "donor count divided by the finite nonnegative positive row sum; no clipping or pseudocount",
            "value_abstention": "wrong row count/width, header/donor/recipient identity mismatch, or negative values refuse; within a well-formed row, missing/blank cells, nonfinite values, or zero-sum values retain the row and abstain; no missing value is zero-filled or invented",
            "donor_share_output": "donor_metrics.tsv lists every recipient and donor with retained raw count, raw state, normalized share, vector total, and vector status for native and common23",
            "native": "panel-native donors",
            "common23": "same 23 donors in both panels; ABD_0339 excluded from numerator and denominator",
            "removed_donor_mass": "raw ABD_0339 count and its share of the 24-donor native total",
            "tvd": "0.5 * sum(abs(p_i - q_i)) on identical donor support",
            "top1_top3_tie_tolerance": TIE_TOL,
            "top1_margin": "unrounded p1-p2, zero if top-1 is tied",
            "donor_panel_pairs": "common-23 normalized TVD, same window/recipient/density/parameter",
            "density_pairs": "native vector TVD for full-vs-odd and full-vs-even, same panel/recipient/window/parameter",
            "parameter_pairs": "native vector TVD for (100,0.01) vs (1000,0.001), same panel/recipient/window/density",
            "target_gate": "callability eligibility; ineligible targets abstain",
            "parameter_selection": "none",
            "windows": "reported separately; never pooled",
            "odd_even": "not independent replicates",
        },
        "abstentions": counts["abstentions"],
        "windows_pooled": False,
        "parameter_selection": False,
        "per_run_status_sha256": {
            command["combination_id"]: si.sha256_file(Path(command["status_path"]))
            for command in all_commands
        },
    }
    _write_summary_files(batch_root, conditions, pairs, summary)
    return summary


def summarize_batch(
    batch_root: Path = BATCH_ROOT,
    pilot_root: Path = PILOT_ROOT,
    run_root: Path = RUN_DIR,
) -> dict[str, Any]:
    context = _load_source_context(pilot_root, run_root)
    batch_root = _validate_batch_root_location(
        batch_root, run_root, pilot_root, must_be_fresh=False
    )
    return _summarize_batch(context, batch_root)


def run_remaining(
    batch_root: Path = BATCH_ROOT,
    *,
    execute: bool = False,
    pilot_root: Path = PILOT_ROOT,
    run_root: Path = RUN_DIR,
) -> dict[str, Any]:
    context = _load_source_context(pilot_root, run_root)
    batch_root = _validate_fresh_batch_root(batch_root, run_root, pilot_root)
    commands = _build_batch_plan(context, batch_root)
    counts = context["counts"]
    if not execute:
        return {
            "mode": "batch-preflight",
            "executed": False,
            "cp_invoked": False,
            "batch_root": str(batch_root),
            "source_manifest": {
                "path": context["manifest_path"],
                "sha256": context["manifest_sha256"],
            },
            "batch_script": _batch_script_entry(),
            "runner_implementation": {
                "path": context["runner_path"],
                "sha256": context["runner_sha256"],
            },
            "first_probe": context["first_probe"],
            "authorization": {
                "source_plan_scope": "R84 first probe only",
                "source_manifest_authorized_combination_ids": [sp.FIRST_COMBINATION_ID],
                "new_batch_scope": "remaining 23 combinations, explicitly separate from the source plan",
                "old_manifest_mutated": False,
                "first_combination_rerun": False,
                "auto_expansion": False,
                "requires_explicit_execute_flag": True,
            },
            "full_combination_count": 24,
            "remaining_combination_count": 23,
            "counts": counts,
            "r84_manifest_simplified_counts_not_reused": {
                "donor_panel_pair_count": 66,
                "density_pair_count": 44,
                "fixed_parameter_pair_count": 66,
            },
            "commands": commands,
        }
    sp._make_dir(batch_root)
    manifest = _batch_manifest(context, commands, batch_root)
    manifest_path = batch_root / BATCH_MANIFEST_NAME
    _write_json(manifest_path, manifest)
    manifest_sha = si.sha256_file(manifest_path)
    for command in commands:
        _execute_command(
            command,
            batch_root,
            manifest_sha,
            context["manifest_path"],
            context["manifest_sha256"],
            manifest["batch_script"],
        )
    summary = summarize_batch(batch_root, pilot_root, run_root)
    return {
        "mode": "batch-run",
        "executed": len(commands),
        "cp_invoked": True,
        "batch_root": str(batch_root),
        "batch_manifest_sha256": manifest_sha,
        "summary": summary,
    }


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Wheat CP stability remaining-23 batch")
    subparsers = parser.add_subparsers(dest="mode", required=True)
    run = subparsers.add_parser(
        "run-remaining",
        help="verify and either dry-run or explicitly execute the remaining 23 combinations",
    )
    run.add_argument("--out", default=str(BATCH_ROOT), help="fresh direct-child batch directory")
    run.add_argument("--execute", action="store_true", help="explicitly authorize real CP calls")
    summarize = subparsers.add_parser("summarize", help="recompute and write metrics without CP")
    summarize.add_argument("--out", default=str(BATCH_ROOT), help="existing batch directory")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    try:
        if args.mode == "run-remaining":
            result = run_remaining(Path(args.out), execute=args.execute)
        else:
            result = summarize_batch(Path(args.out))
    except FileExistsError as exc:
        print(f"REFUSED existing output: {exc}", file=sys.stderr)
        return 2
    except Refusal as exc:
        print(f"REFUSED: {exc}", file=sys.stderr)
        return 2
    except OSError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    sys.stdout.write(sp._json_text(result))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
