#!/usr/bin/env python3
"""Verify LR24 -a 0 0 OOB CP outputs without invoking CP.

The checks use the installed 53run conventions: 24 recipients/donors, fixed
`-i 0 -n -M`, 23 self-excluded donor haplotypes, and the old independent
forward tolerance (absolute 1e-6, per called site 1e-8).  The `-n` value is
the CP Ne value and is not divided by the donor count.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from predictive_oob_corners import forward

N_PEOPLE = 24
N_DONORS = 23
PARAM_TOL = 1e-10
FORWARD_ABS_TOL = 1e-6
FORWARD_CALL_TOL = 1e-8
LEGACY_CHUNK_TOL = 1e-6


def _inputs(phase_text, ids_text, rec_text):
    lines = phase_text.splitlines()
    if len(lines) < 4:
        raise ValueError("Malformed donors.phase header")
    n = int(lines[0])
    sites = int(lines[1])
    positions = [int(x) for x in lines[2].split()[1:]]
    sequences = lines[3:]
    if n != N_PEOPLE or len(sequences) != N_PEOPLE or sites <= 0:
        raise ValueError("Expected 24 phase rows")
    if len(positions) != sites or any(len(s) != sites for s in sequences):
        raise ValueError("Phase site count mismatch")
    if any(not s or set(s) - set("019") for s in sequences):
        raise ValueError("Invalid phase sequence")
    if any(b <= a for a, b in zip(positions, positions[1:])):
        raise ValueError("Positions are not strictly increasing")
    samples = [line.split()[0] for line in ids_text.splitlines() if line.strip()]
    if len(samples) != N_PEOPLE or len(set(samples)) != N_PEOPLE:
        raise ValueError("Expected 24 unique donor IDs")
    rate_lines = rec_text.splitlines()
    if not rate_lines:
        raise ValueError("Missing donors.rec")
    rate_positions = []
    rates = []
    for line in rate_lines[1:]:
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) < 2:
            raise ValueError("Malformed donors.rec row")
        rate_positions.append(int(fields[0]))
        rates.append(float(fields[1]))
    if rate_positions != positions:
        raise ValueError("Rate position order mismatch")
    if len(rates) != sites or any(not math.isfinite(x) or x < 0 for x in rates):
        raise ValueError("Rate count mismatch")
    return samples, sequences, positions, rates


def _em_rows(text):
    lines = text.splitlines()
    if not lines or len(lines) % 2:
        raise ValueError("Malformed .EMprobs layout")
    rows = []
    for k in range(0, len(lines), 2):
        header = lines[k].strip()
        if not header.startswith("EMPAR for "):
            raise ValueError("Missing EMPAR header")
        recipient = header[len("EMPAR for "):]
        fields = lines[k + 1].split()
        if not recipient or len(fields) != 4 or fields[0] != "0":
            raise ValueError("Expected one -i 0 EMPAR row")
        try:
            values = [float(x) for x in fields[1:]]
        except ValueError as exc:
            raise ValueError("Non-numeric .EMprobs field") from exc
        if any(not math.isfinite(x) for x in values):
            raise ValueError("Non-finite .EMprobs value")
        rows.append({
            "id": recipient,
            "logL": values[0],
            "Ne": values[1],
            "mu": values[2],
        })
    return rows


def _chunk_rows(text):
    lines = text.splitlines()
    if not lines:
        raise ValueError("Empty .chunkcounts")
    header = lines[0].split()
    rows = []
    for line in lines[1:]:
        fields = line.split()
        if not fields:
            raise ValueError("Empty .chunkcounts row")
        try:
            values = [float(x) for x in fields[1:]]
        except ValueError as exc:
            raise ValueError("Non-numeric .chunkcounts field") from exc
        rows.append({"id": fields[0], "values": values})
    return header, rows


def _fixed(row, ne, mu):
    if not math.isclose(row["Ne"], ne, rel_tol=0.0, abs_tol=PARAM_TOL):
        raise ValueError(f"Wrong fixed Ne for {row['id']}")
    if not math.isclose(row["mu"], mu, rel_tol=0.0, abs_tol=PARAM_TOL):
        raise ValueError(f"Wrong fixed mutation for {row['id']}")


def verify_text(phase_text, ids_text, rec_text, em_text, chunk_text, ne, mu,
                *, legacy_em_text=None, legacy_chunk_text=None,
                legacy_recipient=None):
    """Validate all-24 all-vs-all outputs supplied as in-memory text."""
    if not math.isfinite(ne) or ne <= 0 or not math.isfinite(mu) or not 0 <= mu <= 1:
        raise ValueError("Ne must be positive and mutation in [0, 1]")
    samples, sequences, positions, rates = _inputs(phase_text, ids_text, rec_text)

    em = _em_rows(em_text)
    if [row["id"] for row in em] != samples:
        raise ValueError(".EMprobs recipient order mismatch")
    header, chunk = _chunk_rows(chunk_text)
    if header != ["Recipient"] + samples:
        raise ValueError(".chunkcounts donor order mismatch")
    if [row["id"] for row in chunk] != samples:
        raise ValueError(".chunkcounts recipient order mismatch")
    if len(em) != N_PEOPLE or len(chunk) != N_PEOPLE:
        raise ValueError("Expected 24 x 24 matrix")

    matrix = []
    min_row_sum = math.inf
    for i, row in enumerate(chunk):
        if len(row["values"]) != N_PEOPLE:
            raise ValueError("Expected 24 donor columns")
        values = row["values"]
        if any(not math.isfinite(x) or x < 0 for x in values):
            raise ValueError(f"Negative or non-finite chunk count for {row['id']}")
        if values[i] != 0.0:
            raise ValueError(f"Self chunk count is not zero for {row['id']}")
        row_sum = math.fsum(values)
        if row_sum <= 0:
            raise ValueError(f"Non-positive row sum for {row['id']}")
        min_row_sum = min(min_row_sum, row_sum)
        matrix.append(values)

    max_abs = 0.0
    max_call = 0.0
    for i, row in enumerate(em):
        _fixed(row, ne, mu)
        target = sequences[i]
        donors = [s for j, s in enumerate(sequences) if j != i]
        if len(donors) != N_DONORS:
            raise ValueError("Self-exclusion did not leave 23 donors")
        called = sum(base in "01" for base in target)
        if called <= 0:
            raise ValueError(f"No called sites for {row['id']}")
        vector = forward(donors, target, positions, rates, ne, mu)
        diff = abs(vector - row["logL"])
        per_call = diff / called
        if diff > FORWARD_ABS_TOL or per_call > FORWARD_CALL_TOL:
            raise ValueError(f"Official/vector mismatch for {row['id']}")
        max_abs = max(max_abs, diff)
        max_call = max(max_call, per_call)

    if (legacy_em_text is None) != (legacy_chunk_text is None):
        raise ValueError("Provide both legacy .EMprobs and .chunkcounts")
    legacy = None
    if legacy_em_text is not None:
        old_em = _em_rows(legacy_em_text)
        if len(old_em) != 1:
            raise ValueError("Legacy .EMprobs must contain one recipient")
        old_header, old_chunk = _chunk_rows(legacy_chunk_text)
        if len(old_chunk) != 1:
            raise ValueError("Legacy .chunkcounts must contain one recipient")
        old_id = old_em[0]["id"]
        if old_chunk[0]["id"] != old_id:
            raise ValueError("Legacy recipient mismatch")
        if legacy_recipient is not None and old_id != legacy_recipient:
            raise ValueError("Unexpected legacy recipient")
        if old_id not in samples:
            raise ValueError("Legacy recipient absent from all-24 output")
        if old_header != ["Recipient"] + samples:
            raise ValueError("Legacy donor order mismatch")
        if len(old_chunk[0]["values"]) != N_PEOPLE:
            raise ValueError("Legacy chunk count width mismatch")
        idx = samples.index(old_id)
        _fixed(old_em[0], ne, mu)
        legacy_log_diff = abs(old_em[0]["logL"] - em[idx]["logL"])
        target = sequences[idx]
        called = sum(base in "01" for base in target)
        if legacy_log_diff > FORWARD_ABS_TOL or legacy_log_diff / called > FORWARD_CALL_TOL:
            raise ValueError("Legacy/current logL mismatch")
        chunk_diff = max(
            abs(a - b)
            for a, b in zip(old_chunk[0]["values"], matrix[idx])
        )
        if chunk_diff > LEGACY_CHUNK_TOL:
            raise ValueError("Legacy/current chunkcounts mismatch")
        legacy = {
            "recipient": old_id,
            "logL_absolute_difference": legacy_log_diff,
            "logL_per_call_difference": legacy_log_diff / called,
            "chunkcounts_max_absolute_difference": chunk_diff,
        }

    return {
        "valid": True,
        "recipient_count": N_PEOPLE,
        "donor_count": N_DONORS,
        "sites": len(positions),
        "order_match": True,
        "self_zero": True,
        "nonnegative": True,
        "min_row_sum": min_row_sum,
        "ne": ne,
        "mu": mu,
        "ne_scaled_by_donors": False,
        "max_forward_absolute_difference": max_abs,
        "max_forward_per_call_difference": max_call,
        "legacy": legacy,
    }


def load_inputs(phase, ids, rec):
    """Read only the three declared OOB input files."""
    return _inputs(
        Path(phase).read_text(),
        Path(ids).read_text(),
        Path(rec).read_text(),
    )


def verify(phase, ids, rec, emprobs, chunkcounts, ne, mu, *,
           legacy_emprobs=None, legacy_chunkcounts=None, legacy_recipient=None):
    """Validate one all-24 all-vs-all CP corner from file paths."""
    legacy_em_text = Path(legacy_emprobs).read_text() if legacy_emprobs else None
    legacy_chunk_text = (
        Path(legacy_chunkcounts).read_text() if legacy_chunkcounts else None
    )
    return verify_text(
        Path(phase).read_text(),
        Path(ids).read_text(),
        Path(rec).read_text(),
        Path(emprobs).read_text(),
        Path(chunkcounts).read_text(),
        ne,
        mu,
        legacy_em_text=legacy_em_text,
        legacy_chunk_text=legacy_chunk_text,
        legacy_recipient=legacy_recipient,
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase")
    parser.add_argument("ids")
    parser.add_argument("rec")
    parser.add_argument("emprobs")
    parser.add_argument("chunkcounts")
    parser.add_argument("--ne", type=float, required=True)
    parser.add_argument("--mu", type=float, required=True)
    parser.add_argument("--legacy-emprobs")
    parser.add_argument("--legacy-chunkcounts")
    parser.add_argument("--legacy-recipient")
    args = parser.parse_args(argv)
    try:
        result = verify(
            args.phase, args.ids, args.rec, args.emprobs, args.chunkcounts,
            args.ne, args.mu,
            legacy_emprobs=args.legacy_emprobs,
            legacy_chunkcounts=args.legacy_chunkcounts,
            legacy_recipient=args.legacy_recipient,
        )
    except (ValueError, OSError) as exc:
        print(json.dumps({"valid": False, "error": str(exc)}, allow_nan=False))
        return 1
    print(json.dumps(result, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
