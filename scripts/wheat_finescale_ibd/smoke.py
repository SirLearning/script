#!/usr/bin/env python3
"""Engineering-only planted-sharing and donor-mosaic smoke test, in bp."""
import argparse
import csv
import gzip
import json

import numpy as np


def smooth(emission, positions, prior):
    """Forward/backward for P = sI + (1-s)1pi, scaled at each marker."""
    n, k = emission.shape
    forward = np.empty((n, k))
    forward[0] = prior * emission[0]
    forward[0] /= forward[0].sum()
    decay = np.exp(-np.diff(positions) / 500000.0)
    for i in range(1, n):
        s = decay[i - 1]
        forward[i] = (s * forward[i - 1] + (1 - s) * prior) * emission[i]
        forward[i] /= forward[i].sum()
    back = np.ones(k)
    posterior = np.empty((n, k))
    posterior[-1] = forward[-1]
    for i in range(n - 2, -1, -1):
        val = emission[i + 1] * back
        s = decay[i]
        back = s * val + (1 - s) * np.dot(prior, val)
        back /= back.sum()
        posterior[i] = forward[i] * back
        posterior[i] /= posterior[i].sum()
    return posterior


def tracts(post, pos, callable_mask):
    calls = []
    start = None
    for i, value in enumerate(np.r_[post >= .9, False]):
        if value and start is None:
            start = i
        elif not value and start is not None:
            if callable_mask[start:i].sum() >= 20:
                calls.append((int(pos[start]), int(pos[i - 1])))
            start = None
    return calls


def longest(calls):
    return max((end - start + 1 for start, end in calls), default=0)


def overlap(calls, start, end):
    return sum(max(0, min(b, end) - max(a, start) + 1) for a, b in calls)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("vcf")
    p.add_argument("metadata")
    p.add_argument("output")
    p.add_argument("--seed", type=int, default=20261219)
    p.add_argument("--markers", type=int, default=1000)
    args = p.parse_args()
    with open(args.metadata, newline="") as f:
        meta_rows = list(csv.DictReader(f, delimiter="\t"))
    metadata = {r["sample"]: r["type"] for r in meta_rows}
    if len(metadata) != len(meta_rows):
        raise ValueError("Duplicate metadata IDs")
    rng = np.random.default_rng(args.seed)
    with gzip.open(args.vcf, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                ids = line.rstrip().split("\t")[9:]
                break
        else:
            raise ValueError("Missing VCF header")
        if len(ids) != len(set(ids)):
            raise ValueError("Duplicate sample IDs")
        selected = []
        for label in ("LR", "CL"):
            eligible = sorted(i for i in ids if metadata.get(i) == label)
            if len(eligible) < 64:
                raise ValueError(f"Insufficient {label} samples")
            selected.extend(rng.permutation(eligible)[:64].tolist())
        indices = [ids.index(i) for i in selected]
        rows, positions, chrom = [], [], None
        for line in f:
            x = line.rstrip().split("\t")
            if len(x) != len(ids) + 9:
                raise ValueError("Invalid VCF record width")
            if chrom is None:
                chrom = x[0]
            if x[0] != chrom:
                raise ValueError("Input must contain one chromosome")
            if len(x[3]) != 1 or x[3] not in "ACGT" or len(x[4]) != 1 or x[4] not in "ACGT" or x[3] == x[4]:
                continue
            if positions and int(x[1]) <= positions[-1]:
                raise ValueError("Coordinates must be strictly increasing")
            gt = x[8].split(":").index("GT")
            calls = []
            for j in indices:
                allele = x[9 + j].split(":")[gt].replace("|", "/")
                parts = allele.split("/")
                if len(parts) != 2 or any(a not in ("0", "1", ".") for a in parts):
                    raise ValueError(f"Invalid diploid GT at {x[0]}:{x[1]} sample {ids[j]}")
                calls.append(0 if allele == "0/0" else 1 if allele == "1/1" else -1)
            positions.append(int(x[1]))
            rows.append(calls)
    if args.markers < 40 or len(rows) < args.markers:
        raise ValueError("Insufficient ordered biallelic SNPs")
    take = np.linspace(0, len(rows) - 1, args.markers, dtype=int)
    pos = np.asarray(positions)[take]
    if pos[-1] - pos[0] < 1000000:
        raise ValueError("Input span is shorter than planted tract")
    centre = (int(pos[0]) + int(pos[-1])) // 2
    low, high = centre - 500000, centre + 499999
    data = np.asarray(rows, dtype=np.int8)[take]
    # Each class contributes 32 train, 16 tuning and 16 held out.
    train = list(range(32)) + list(range(64, 96))
    tune = list(range(32, 48)) + list(range(96, 112))
    hold = list(range(48, 64)) + list(range(112, 128))
    assert len(set(train) | set(tune) | set(hold)) == 128
    results = {}
    for stride in (1, 2):
        x, bp = data[::stride], pos[::stride]
        training = x[:, train]
        af = []
        for group in (training[:, :32], training[:, 32:]):
            af.append(((group == 1).sum(axis=1) + 1) / ((group >= 0).sum(axis=1) + 2))

        def call_pair(i, j, planted=False):
            a, b = x[:, i], x[:, j].copy()
            joint = (a >= 0) & (b >= 0)
            if planted:
                mask = joint & (bp >= low) & (bp <= high)
                b[mask] = a[mask]
            freq = af[0 if i < 64 else 1]
            background = np.where(b == 1, freq, 1 - freq)
            emission = np.ones((len(bp), 2))
            emission[joint, 0] = background[joint]
            emission[joint, 1] = np.where(a[joint] == b[joint], .99, .01)
            calls = tracts(smooth(emission, bp, np.array([.98, .02]))[:, 1], bp, joint)
            return calls, low, high, int(joint.sum()), int((joint & (bp >= low) & (bp <= high)).sum())

        def pair_audit(i, j):
            joint = (x[:, i] >= 0) & (x[:, j] >= 0)
            region = (bp >= low) & (bp <= high)
            n_joint, n_region, n_region_joint = int(joint.sum()), int(region.sum()), int(joint[region].sum())
            reasons = []
            if n_joint / len(bp) < .5:
                reasons.append("whole_interval_below_0.5")
            if not n_region:
                reasons.append("empty_planted_interval")
            elif n_region_joint / n_region < .5:
                reasons.append("planted_interval_below_0.5")
            return {"samples": [selected[i], selected[j]], "joint_called": n_joint, "markers": len(bp),
                    "planted_joint_called": n_region_joint, "planted_markers": n_region,
                    "eligible": not reasons, "exclusion_reasons": reasons}

        tune_audit = [pair_audit(tune[i], tune[i + 1]) for i in range(0, 32, 2)]
        hold_audit = [pair_audit(hold[i], hold[i + 1]) for i in range(0, 32, 2)]
        tune_pairs = [(tune[i], tune[i + 1]) for i in range(0, 32, 2) if tune_audit[i // 2]["eligible"]]
        tune_lengths = [longest(call_pair(i, j)[0]) for i, j in tune_pairs]
        floor = float(np.quantile(tune_lengths, .95)) if tune_lengths else None
        pairs = []
        for i in range(0, 32, 2):
            if not hold_audit[i // 2]["eligible"] or floor is None:
                pairs.append({"samples": [selected[hold[i]], selected[hold[i + 1]]], "excluded": True, "reason": "no_eligible_tuning_pairs" if floor is None else "callability"})
                continue
            orig, low, high, joint, joint_planted = call_pair(hold[i], hold[i + 1])
            planted, _, _, _, _ = call_pair(hold[i], hold[i + 1], True)
            raw_orig, raw_planted = orig, planted
            orig = [c for c in orig if c[1] - c[0] + 1 >= floor]
            planted = [c for c in planted if c[1] - c[0] + 1 >= floor]
            pairs.append({"samples": [selected[hold[i]], selected[hold[i + 1]]], "joint_callable": joint, "joint_callable_planted_window": joint_planted,
                          "excluded": False, "original_calls_before_floor": raw_orig, "planted_calls_before_floor": raw_planted,
                          "planted_overlap_before_floor_bp": overlap(raw_planted, low, high), "original_calls": orig, "planted_calls": planted,
                          "planted_overlap_bp": overlap(planted, low, high)})
        # Synthetic target: two distinct training donors switch at the midpoint.
        donor1, donor2 = 0, 32
        midpoint = len(bp) // 2
        target = np.r_[training[:midpoint, donor1], training[midpoint:, donor2]]
        freq = ((training == 1).sum(axis=1) + 1) / ((training >= 0).sum(axis=1) + 2)
        background = np.where(target == 1, freq, 1 - freq)
        emissions = np.ones(training.shape, dtype=float)
        for j in range(64):
            valid = (target >= 0) & (training[:, j] >= 0)
            emissions[valid, j] = np.where(target[valid] == training[valid, j], .99, .01)
            missing_donor = (target >= 0) & (training[:, j] < 0)
            emissions[missing_donor, j] = background[missing_donor]
        posterior = smooth(emissions, bp, np.full(64, 1 / 64))
        truth = np.r_[np.full(midpoint, donor1), np.full(len(bp) - midpoint, donor2)]
        eligible = target >= 0
        accuracy = float((posterior.argmax(axis=1)[eligible] == truth[eligible]).mean()) if eligible.any() else None
        r2, distances = [], []
        for i in range(len(bp) - 1):
            a, b = training[i], training[i + 1]
            valid = (a >= 0) & (b >= 0)
            if valid.sum() < 20:
                continue
            av, bv = a[valid].astype(float), b[valid].astype(float)
            if av.var() and bv.var():
                r2.append(float(np.corrcoef(av, bv)[0, 1] ** 2))
                distances.append(int(bp[i + 1] - bp[i]))
        results[str(stride)] = {"markers": len(bp), "max_gap_bp": int(np.diff(bp).max()), "adjacent_r2_median": float(np.median(r2)) if r2 else None, "adjacent_r2_n": len(r2), "adjacent_distance_median_bp": float(np.median(distances)) if distances else None, "tune_eligible": len(tune_pairs), "tune_total": 16, "holdout_eligible": sum(not z["excluded"] for z in pairs), "holdout_total": 16, "tune_pair_audit": tune_audit, "holdout_pair_audit": hold_audit, "tune_longest_bp": tune_lengths, "tune_floor_bp": floor,
                                "holdout_pairs": pairs, "mosaic_top1": accuracy,
                                "mosaic_callable": int(eligible.sum()), "mosaic_exact_ties": int(((posterior == posterior.max(axis=1, keepdims=True)).sum(axis=1)[eligible] > 1).sum()),
                                "donor_ids": [selected[train[donor1]], selected[train[donor2]]]}
    result = {"purpose": "engineering smoke only; no biological inference", "limitations": "Unknown relatedness; training donors create the mosaic; posterior is conditional on this donor panel. Top-1 ties resolve to the first donor. Untouched pair calls are not a false-positive rate. All VCF samples, including held-out lines, contributed to upstream MAF and missingness ascertainment; partitions are independent only for model frequency and threshold estimation.", "seed": args.seed,
              "input_samples": len(ids), "metadata_unmatched_input_samples": sum(i not in metadata for i in ids),
              "eligible_lr": sum(metadata.get(i) == "LR" for i in ids), "eligible_cl": sum(metadata.get(i) == "CL" for i in ids),
              "samples": {"train": [selected[i] for i in train], "tune": [selected[i] for i in tune], "holdout": [selected[i] for i in hold]},
              "eligibility": "joint homozygous called fraction >= 0.5 across interval and planted interval; zero denominator excluded", "chromosome": chrom, "position_start": int(pos[0]), "position_end": int(pos[-1]), "planted_start": low, "planted_end": high, "results": results}
    with open(args.output, "x") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
