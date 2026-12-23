#!/usr/bin/env python3
"""Describe sample-level tree-neighbour stability at two validated levels.

The main K5/K10/evolution metrics retain the existing 50run reference method:
all available leaves, ten nearest tree neighbours with every kth-distance tie,
and the real retained-neighbour count as denominator.  A separate
evolution-classified view removes uncertain, corrected, other-hexaploid and
high-N labels only from evolution comparisons.  PCA/Q top fields are copied
from 32run; they are related descriptive evidence, not independent truth.
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import datetime
import io
import json
import os
from pathlib import Path
import resource
import statistics
import sys
import time

for _key in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "NUMBA_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_key] = "1"
sys.dont_write_bytecode = True

_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import numpy as np  # noqa: E402
from scipy.sparse.csgraph import dijkstra  # noqa: E402

from scripts import assess_4dtv_ladder as ladder  # noqa: E402
from scripts import assess_4dtv_queue as queue  # noqa: E402
from scripts import assess_4dtv_reference as refs  # noqa: E402
from scripts import assess_4dtv_trees as trees  # noqa: E402

BASE = trees.BASE
QUEUE_DIR = queue.QUEUE
GRADIENT_DIR = queue.GRADIENT
OLD_INPUTS = queue.OLD_INPUTS
SUBGENOMES = "ABD"
SEED = 20261219
NEIGHBOR_K = 10
STABILITY_MIN_SHARE = 0.60

AUTO_FIELDS = (
    "k5_neighbors_match",
    "k5_random_match",
    "k10_neighbors_match",
    "k10_random_match",
    "evolution_neighbors_match",
    "evolution_random_match",
    "pca_neighbors_distance",
    "pca_random_distance",
)
LABEL_DIMENSIONS = ("k5", "k10", "evolution")
STABLE_DIMENSIONS = ("k5", "k10", "evolution", "evolution_known")
TOP_FIELDS = (
    "pc10_top",
    "pc10_share",
    "pc10_own",
    "pc10_nearest5",
    "pc20_top",
    "pc20_share",
    "pc20_own",
    "q10_top",
    "q10_share",
    "q10_own",
    "q10_nearest5",
    "q5_top",
    "q5_share",
    "q5_own",
    "candidate",
    "sensitivity",
    "N_over_50pct",
)
EVIDENCE_FIELDS = (
    "subgenome",
    "sample",
    "evolution_classified",
    "label",
    *TOP_FIELDS,
)
FOCUS_REASONS = (
    "k5_stable_cross_group",
    "k10_stable_cross_group",
    "evolution_known_stable_cross_group",
    "pcq_candidate_supports_stable_evolution_cross_group",
    "pcq_sensitivity_supports_stable_evolution_cross_group",
)


def _normalise_levels(levels):
    return ladder._normalise_levels(levels)


def _output_name(levels, now=None):
    lower, upper = _normalise_levels(levels)
    now = datetime.now().astimezone() if now is None else now
    return f"sample-stability-{lower}-{upper}-{now.strftime('%Y%m%dT%H%M%S')}"


def _source_fingerprint():
    sources = queue.source_fingerprint()
    for path in (Path(__file__), Path(ladder.__file__)):
        sources[str(path)] = trees.sha256(path)
    return sources


def _parse_n_over_50(value):
    text = str(value).strip().lower()
    if text in ("0", "false", "no"):
        return False
    if text in ("1", "true", "yes"):
        return True
    raise ValueError(f"invalid N_over_50pct value: {value!r}")


def evolution_label_known(label, n_over_50):
    """Whether a raw evolution label is usable as a known reference label."""
    if not isinstance(label, str) or not label.strip():
        return False
    text = label.strip().lower()
    if text.startswith(("unsure", "corrected")) or text == "other hexaploids":
        return False
    return not n_over_50


def summarize_labels(labels):
    """Return most-frequent-label counts for one retained neighbour set."""
    labels = list(labels)
    denominator = len(labels)
    if not denominator:
        return {
            "label": None,
            "share": None,
            "tie": None,
            "tied_labels": [],
            "denominator": 0,
        }
    counts = Counter(labels)
    top_count = max(counts.values())
    winners = sorted(label for label, count in counts.items() if count == top_count)
    tie = len(winners) > 1
    return {
        "label": None if tie else winners[0],
        "share": top_count / denominator,
        "tie": tie,
        "tied_labels": winners,
        "denominator": denominator,
    }


def stable_across_replicates(rows, dimension, *, require_anchor_known=False):
    """Three-replicate display rule; this is not a statistical test."""
    if len(rows) != 3:
        raise ValueError("exactly three replicate rows are required")
    labels = set()
    for row in rows:
        if dimension == "evolution_known":
            if require_anchor_known and not row["evolution_known"]["anchor_known"]:
                return False
            top = row["evolution_known"]["top"]
        elif dimension in LABEL_DIMENSIONS:
            top = row["top"][dimension]
        else:
            raise ValueError(f"unknown stability dimension: {dimension}")
        if top["label"] is None or top["tie"] is not False or top["share"] is None:
            return False
        if top["share"] < STABILITY_MIN_SHARE:
            return False
        labels.add(top["label"])
    return len(labels) == 1


def _paths(sg):
    return refs.input_paths(sg)


def load_evolution_evidence(path):
    """Load selected 32run fields keyed by (subgenome, sample)."""
    rows = {}
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"missing header: {path}")
        missing_columns = sorted(set(EVIDENCE_FIELDS) - set(reader.fieldnames))
        if missing_columns:
            raise ValueError(
                f"missing columns in {path}: {', '.join(missing_columns)}"
            )
        for row in reader:
            key = (row["subgenome"], row["sample"])
            if not all(key):
                raise ValueError(f"blank sample key in {path}")
            if key in rows:
                raise ValueError(f"duplicate key {key} in {path}")
            n_over = _parse_n_over_50(row["N_over_50pct"])
            rows[key] = {
                "evolution_classified": row["evolution_classified"],
                "normalized_label": row["label"],
                "n_over_50": n_over,
                "fields": {field: row[field] for field in TOP_FIELDS},
            }
    return rows


def _top_row(labels):
    top = summarize_labels(labels)
    return top


def _score_row(anchor, neighbors, controls, reference, known_evolution):
    scored = refs.score(anchor, neighbors, controls, reference)
    top = {
        dimension: _top_row(
            [reference[name]["labels"][index] for name in neighbors]
        )
        for index, dimension in enumerate(LABEL_DIMENSIONS)
    }
    known_neighbors = [name for name in neighbors if known_evolution[name]]
    known_top = _top_row(
        [reference[name]["labels"][2] for name in known_neighbors]
    )
    anchor_known = known_evolution[anchor]
    known_self_match = None
    if anchor_known and known_neighbors:
        own_label = reference[anchor]["labels"][2]
        known_self_match = sum(
            reference[name]["labels"][2] == own_label for name in known_neighbors
        ) / len(known_neighbors)
    return {
        "sample": anchor,
        "neighbor_count": len(neighbors),
        **scored,
        "top": top,
        "evolution_known": {
            "anchor_known": anchor_known,
            "top": known_top,
            "self_match": known_self_match,
            "denominator": len(known_neighbors),
            "no_neighbors": not known_neighbors,
        },
    }


def analyse_tree(
    tree,
    sg,
    reference,
    known_evolution,
    *,
    seed=SEED,
    k=NEIGHBOR_K,
):
    """Analyse every available leaf; retain all ties at the kth distance."""
    names = sorted(set(tree.names) & set(reference))
    if len(names) != len(tree.names):
        missing = sorted(set(tree.names) - set(reference))
        raise ValueError(
            f"{sg}: missing complete reference samples: "
            f"{', '.join(missing[:10])}"
        )
    if len(names) <= k:
        raise ValueError(f"{sg}: insufficient complete reference samples")
    nodes = np.asarray([tree.name_to_node[name] for name in names], dtype=np.int64)
    graph = refs.tree_graph(tree)
    rows = []
    for start in range(0, len(names), 32):
        batch = np.arange(start, min(start + 32, len(names)), dtype=np.int64)
        distances = np.atleast_2d(
            dijkstra(
                graph,
                directed=False,
                indices=nodes[batch],
                unweighted=True,
            )
        )[:, nodes]
        for idx, values in zip(batch, distances):
            neighbors = refs.neighbour_indices(values, idx, k)
            neighbor_names = [names[i] for i in neighbors]
            pool = np.delete(np.arange(len(names), dtype=np.int64), idx)
            control_rng = np.random.default_rng(
                refs.seed_for(seed, sg, names[idx])
            )
            controls = control_rng.choice(
                pool, size=len(neighbors), replace=False
            )
            rows.append(
                _score_row(
                    names[idx],
                    neighbor_names,
                    [names[i] for i in controls],
                    reference,
                    known_evolution,
                )
            )
    return names, rows


def _summary(values):
    return {
        "min": min(values),
        "median": statistics.median(values),
        "max": max(values),
    }


def _tree_summary(spec, tree, rows):
    known_denominators = [
        row["evolution_known"]["denominator"] for row in rows
    ]
    known_self = [
        row["evolution_known"]["self_match"]
        for row in rows
        if row["evolution_known"]["self_match"] is not None
    ]
    top_ties = {
        dimension: sum(bool(row["top"][dimension]["tie"]) for row in rows)
        for dimension in LABEL_DIMENSIONS
    }
    top_ties["evolution_known"] = sum(
        bool(row["evolution_known"]["top"]["tie"]) for row in rows
    )
    return {
        "id": spec["id"],
        "subgenome": spec["subgenome"],
        "level": spec["level"],
        "rep": spec["rep"],
        "path": spec["path"],
        "tree_sha256": spec["tree_sha256"],
        "input": spec["alignment"],
        "input_sha256": spec["input_sha256"],
        "leaves": len(tree.names),
        "eligible": len(rows),
        "sampled": len(rows),
        "neighbor_count": _summary(
            [row["neighbor_count"] for row in rows]
        ),
        "ties": sum(row["neighbor_count"] > NEIGHBOR_K for row in rows),
        "max_neighbors": max(row["neighbor_count"] for row in rows),
        "top_tie_counts": top_ties,
        "known_no_neighbor_count": sum(
            row["evolution_known"]["no_neighbors"] for row in rows
        ),
        "anchor_known_count": sum(
            row["evolution_known"]["anchor_known"] for row in rows
        ),
        "known_denominator": _summary(known_denominators),
        "known_self_match": {
            "n": len(known_self),
            "mean": statistics.mean(known_self) if known_self else None,
        },
        "means": {
            field: float(np.mean([row[field] for row in rows]))
            for field in AUTO_FIELDS
        },
    }


def _pcq_comparison(evidence, anchor_known, stable_top, own_label):
    comparable = bool(anchor_known and stable_top is not None)
    result = {
        "comparable": comparable,
        "stable_evolution_top": stable_top if stable_top is not None else None,
        "pc10_matches_evolution_top": None,
        "pc20_matches_evolution_top": None,
        "q10_matches_evolution_top": None,
        "q5_matches_evolution_top": None,
        "candidate_available": bool(evidence["candidate"].strip()),
        "candidate_matches_evolution_top": None,
        "candidate_differs_own": None,
        "sensitivity_supports": False,
    }
    if not comparable:
        return result
    for field in ("pc10_top", "pc20_top", "q10_top", "q5_top"):
        value = evidence[field].strip()
        result[f"{field[:-4]}_matches_evolution_top"] = bool(
            value and value != "tie" and value == stable_top
        )
    candidate = evidence["candidate"].strip()
    if candidate:
        result["candidate_matches_evolution_top"] = candidate == stable_top
        result["candidate_differs_own"] = candidate != own_label
        result["sensitivity_supports"] = (
            result["candidate_matches_evolution_top"]
            and result["candidate_differs_own"]
            and evidence["sensitivity"].strip().lower() == "true"
        )
    return result


def _aggregate_sample(
    sg,
    level,
    sample,
    reference,
    known_evolution,
    replicate_rows,
    evidence,
):
    rows = [replicate_rows[rep] for rep in (1, 2, 3)]
    own = reference[sample]["labels"]
    anchor_known = known_evolution[sample]
    stable = {
        dimension: stable_across_replicates(rows, dimension)
        for dimension in ("k5", "k10", "evolution")
    }
    stable["evolution_known"] = stable_across_replicates(
        rows,
        "evolution_known",
        require_anchor_known=True,
    )

    top_labels = {}
    for dimension in STABLE_DIMENSIONS:
        if not stable[dimension]:
            top_labels[dimension] = None
        elif dimension == "evolution_known":
            top_labels[dimension] = rows[0]["evolution_known"]["top"]["label"]
        else:
            top_labels[dimension] = rows[0]["top"][dimension]["label"]

    cross = {
        "k5": bool(stable["k5"] and top_labels["k5"] != own[0]),
        "k10": bool(stable["k10"] and top_labels["k10"] != own[1]),
        "evolution_known": bool(
            stable["evolution_known"] and top_labels["evolution_known"] != own[2]
        ),
    }
    pcq = _pcq_comparison(
        evidence["fields"],
        anchor_known,
        top_labels["evolution_known"],
        own[2],
    )
    focus_reasons = []
    if cross["k5"]:
        focus_reasons.append("k5_stable_cross_group")
    if cross["k10"]:
        focus_reasons.append("k10_stable_cross_group")
    if cross["evolution_known"]:
        focus_reasons.append("evolution_known_stable_cross_group")
    if (
        pcq["candidate_matches_evolution_top"]
        and pcq["candidate_differs_own"]
    ):
        focus_reasons.append(
            "pcq_candidate_supports_stable_evolution_cross_group"
        )
    if pcq["sensitivity_supports"]:
        focus_reasons.append(
            "pcq_sensitivity_supports_stable_evolution_cross_group"
        )
    return {
        "subgenome": sg,
        "level": level,
        "sample": sample,
        "own_labels": {"k5": own[0], "k10": own[1], "evolution": own[2]},
        "anchor_known_evolution": anchor_known,
        "replicates": {
            str(rep): replicate_rows[rep] for rep in (1, 2, 3)
        },
        "stable": stable,
        "stable_top_labels": top_labels,
        "stable_cross_group": cross,
        "known_no_neighbors_any": any(
            row["evolution_known"]["no_neighbors"] for row in rows
        ),
        "evidence_32": dict(evidence["fields"]),
        "pcq": pcq,
        "focus_reasons": focus_reasons,
    }


def _level_summary(sg, level, sample_rows, tree_ids):
    stable_counts = {
        dimension: sum(row["stable"][dimension] for row in sample_rows)
        for dimension in STABLE_DIMENSIONS
    }
    cross_counts = {
        dimension: sum(
            row["stable_cross_group"][dimension] for row in sample_rows
        )
        for dimension in ("k5", "k10", "evolution_known")
    }
    reasons = Counter(
        reason
        for row in sample_rows
        for reason in row["focus_reasons"]
    )
    return {
        "subgenome": sg,
        "level": level,
        "samples": len(sample_rows),
        "tree_ids": tree_ids,
        "stable_counts": stable_counts,
        "stable_cross_counts": cross_counts,
        "known_no_neighbor_replicates": sum(
            row["evolution_known"]["no_neighbors"]
            for sample_row in sample_rows
            for row in sample_row["replicates"].values()
        ),
        "known_no_neighbor_samples": sum(
            row["known_no_neighbors_any"] for row in sample_rows
        ),
        "focus": {
            "n": sum(bool(row["focus_reasons"]) for row in sample_rows),
            "by_reason": dict(sorted(reasons.items())),
        },
    }


def _sample_columns():
    columns = [
        "subgenome",
        "level",
        "sample",
        "own_k5",
        "own_k10",
        "own_evolution",
        "anchor_known_evolution",
    ]
    for rep in (1, 2, 3):
        prefix = f"r{rep}_"
        columns.extend(
            [
                prefix + "neighbor_count",
                prefix + "k5_neighbors_match",
                prefix + "k5_random_match",
                prefix + "k10_neighbors_match",
                prefix + "k10_random_match",
                prefix + "evolution_neighbors_match",
                prefix + "evolution_random_match",
                prefix + "pca_neighbors_distance",
                prefix + "pca_random_distance",
            ]
        )
        for dimension in LABEL_DIMENSIONS:
            columns.extend(
                [
                    prefix + dimension + "_top_label",
                    prefix + dimension + "_top_share",
                    prefix + dimension + "_top_tie",
                    prefix + dimension + "_top_tied_labels",
                ]
            )
        columns.extend(
            [
                prefix + "evolution_known_denominator",
                prefix + "evolution_known_no_neighbors",
                prefix + "evolution_known_top_label",
                prefix + "evolution_known_top_share",
                prefix + "evolution_known_top_tie",
                prefix + "evolution_known_top_tied_labels",
                prefix + "evolution_known_self_match",
            ]
        )
    columns.extend(
        [
            "stable_k5",
            "stable_k10",
            "stable_evolution",
            "stable_evolution_known",
            "stable_cross_group_k5",
            "stable_cross_group_k10",
            "stable_cross_group_evolution_known",
            "known_no_neighbors_any",
        ]
    )
    columns.extend(TOP_FIELDS)
    columns.extend(
        [
            "pcq_comparable",
            "pcq_stable_evolution_top",
            "pc10_matches_evolution_top",
            "pc20_matches_evolution_top",
            "q10_matches_evolution_top",
            "q5_matches_evolution_top",
            "pcq_candidate_available",
            "pcq_candidate_matches_evolution_top",
            "pcq_candidate_differs_own",
            "pcq_sensitivity_supports",
            "focus_reasons",
        ]
    )
    return columns


SAMPLE_COLUMNS = _sample_columns()


def _tsv_value(value):
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (list, tuple)):
        return ";".join(str(item) for item in value)
    return str(value)


def _flat_sample_row(row):
    flat = {
        "subgenome": row["subgenome"],
        "level": row["level"],
        "sample": row["sample"],
        "own_k5": row["own_labels"]["k5"],
        "own_k10": row["own_labels"]["k10"],
        "own_evolution": row["own_labels"]["evolution"],
        "anchor_known_evolution": row["anchor_known_evolution"],
    }
    for rep in (1, 2, 3):
        source = row["replicates"][str(rep)]
        prefix = f"r{rep}_"
        for field in (
            "neighbor_count",
            *AUTO_FIELDS,
        ):
            flat[prefix + field] = source[field]
        for dimension in LABEL_DIMENSIONS:
            top = source["top"][dimension]
            flat[prefix + dimension + "_top_label"] = top["label"]
            flat[prefix + dimension + "_top_share"] = top["share"]
            flat[prefix + dimension + "_top_tie"] = top["tie"]
            flat[prefix + dimension + "_top_tied_labels"] = top["tied_labels"]
        known = source["evolution_known"]
        flat[prefix + "evolution_known_denominator"] = known["denominator"]
        flat[prefix + "evolution_known_no_neighbors"] = known["no_neighbors"]
        flat[prefix + "evolution_known_top_label"] = known["top"]["label"]
        flat[prefix + "evolution_known_top_share"] = known["top"]["share"]
        flat[prefix + "evolution_known_top_tie"] = known["top"]["tie"]
        flat[prefix + "evolution_known_top_tied_labels"] = known["top"][
            "tied_labels"
        ]
        flat[prefix + "evolution_known_self_match"] = known["self_match"]
    for dimension in STABLE_DIMENSIONS:
        flat["stable_" + dimension] = row["stable"][dimension]
    for dimension in ("k5", "k10", "evolution_known"):
        flat["stable_cross_group_" + dimension] = row[
            "stable_cross_group"
        ][dimension]
    flat["known_no_neighbors_any"] = row["known_no_neighbors_any"]
    flat.update(row["evidence_32"])
    flat.update(
        {
            "pcq_comparable": row["pcq"]["comparable"],
            "pcq_stable_evolution_top": row["pcq"][
                "stable_evolution_top"
            ],
            "pc10_matches_evolution_top": row["pcq"][
                "pc10_matches_evolution_top"
            ],
            "pc20_matches_evolution_top": row["pcq"][
                "pc20_matches_evolution_top"
            ],
            "q10_matches_evolution_top": row["pcq"][
                "q10_matches_evolution_top"
            ],
            "q5_matches_evolution_top": row["pcq"][
                "q5_matches_evolution_top"
            ],
            "pcq_candidate_available": row["pcq"]["candidate_available"],
            "pcq_candidate_matches_evolution_top": row["pcq"][
                "candidate_matches_evolution_top"
            ],
            "pcq_candidate_differs_own": row["pcq"][
                "candidate_differs_own"
            ],
            "pcq_sensitivity_supports": row["pcq"]["sensitivity_supports"],
            "focus_reasons": row["focus_reasons"],
        }
    )
    return flat


def _tsv_text(sample_rows):
    buffer = io.StringIO()
    writer = csv.writer(buffer, delimiter="\t", lineterminator="\n")
    writer.writerow(SAMPLE_COLUMNS)
    for row in sample_rows:
        flat = _flat_sample_row(row)
        writer.writerow(
            [_tsv_value(flat[column]) for column in SAMPLE_COLUMNS]
        )
    return buffer.getvalue()


def run_stability(
    levels,
    *,
    queue_dir=None,
    gradient_dir=None,
    old_inputs=None,
    now=None,
):
    """Compute the sample-level result without creating its output directory."""
    lower, upper = _normalise_levels(levels)
    queue_root = Path(QUEUE_DIR if queue_dir is None else queue_dir)
    gradient_root = Path(
        GRADIENT_DIR if gradient_dir is None else gradient_dir
    )
    old = Path(OLD_INPUTS if old_inputs is None else old_inputs)
    root_base = Path(BASE)
    if not queue_root.is_dir():
        raise ValueError(f"queue directory does not exist: {queue_root}")
    if not queue_root.is_absolute():
        raise ValueError(f"queue directory must be absolute: {queue_root}")
    name = _output_name((lower, upper), now)
    output_dir = queue_root / name
    if output_dir.exists() or output_dir.is_symlink():
        raise FileExistsError(
            f"output directory already exists: {output_dir}"
        )

    wall_start, cpu_start = time.monotonic(), time.process_time()
    sources = _source_fingerprint()
    specs, state = ladder.collect_completed_specs(
        (lower, upper),
        gradient_dir=gradient_root,
        old_inputs=old,
    )
    engine = trees.load_engine()
    evidence_all = load_evolution_evidence(
        root_base
        / "32run_v4_evolution_evidence/FastTree/samples.tsv"
    )
    tree_summaries = []
    sample_rows = []
    level_summaries = []
    provenance = {}
    original_alignments = {}
    sample_counts = {}
    reference_counts = {}
    known_counts = {}
    tree_count = 0

    for sg in SUBGENOMES:
        paths = _paths(sg)
        reference = refs.load_reference(sg, paths)
        original = (
            root_base
            / f"17run_v4_nj_4dtv_tree/work/{sg}/{sg}.ml20k.fa"
        )
        names = trees.alignment_names(original)
        original_alignments[sg] = {
            "path": str(original),
            "sha256": trees.sha256(original),
        }
        sample_counts[sg] = len(names)
        reference_counts[sg] = len(reference)
        missing_reference = sorted(set(names) - set(reference))
        if missing_reference:
            raise ValueError(
                f"{sg}: missing complete reference samples: "
                f"{', '.join(missing_reference[:10])}"
            )
        sg_evidence = {
            sample: evidence_all.get((sg, sample)) for sample in names
        }
        missing_evidence = sorted(
            sample for sample, row in sg_evidence.items() if row is None
        )
        if missing_evidence:
            raise ValueError(
                f"{sg}: missing 32run evolution evidence: "
                f"{', '.join(missing_evidence[:10])}"
            )
        known_evolution = {}
        for sample in names:
            record = reference[sample]
            evidence = sg_evidence[sample]
            raw_label = record["labels"][2]
            if evidence["evolution_classified"] != raw_label:
                raise ValueError(
                    f"{sg}/{sample}: evolution label differs between "
                    "reference inputs"
                )
            known = evolution_label_known(
                raw_label, evidence["n_over_50"]
            )
            if known and evidence["normalized_label"].strip() != raw_label.strip():
                raise ValueError(
                    f"{sg}/{sample}: known evolution label differs from "
                    "its normalized 32run label"
                )
            known_evolution[sample] = known
        known_counts[sg] = {
            "known": sum(known_evolution.values()),
            "excluded": len(names) - sum(known_evolution.values()),
        }
        provenance[sg] = {
            key: {
                "path": str(path),
                "sha256": trees.sha256(path),
            }
            for key, path in paths.items()
        }
        provenance[sg]["alignment"] = original_alignments[sg]
        sg_specs = [spec for spec in specs if spec["subgenome"] == sg]
        if len(sg_specs) != 6:
            raise ValueError(f"{sg}: expected six selected trees")

        for level in (lower, upper):
            level_specs = sorted(
                (spec for spec in sg_specs if spec["level"] == level),
                key=lambda spec: spec["rep"],
            )
            if len(level_specs) != 3 or [
                spec["rep"] for spec in level_specs
            ] != [1, 2, 3]:
                raise ValueError(
                    f"{sg}/{level}: expected three replicate trees"
                )
            replicate_rows = {}
            tree_ids = []
            for spec in level_specs:
                tree, _ = trees.describe_tree(engine, spec)
                if tree.names != names:
                    raise ValueError(
                        f"{spec['id']}: leaves differ from original alignment"
                    )
                _, rows = analyse_tree(
                    tree,
                    sg,
                    reference,
                    known_evolution,
                    seed=SEED,
                    k=NEIGHBOR_K,
                )
                if [row["sample"] for row in rows] != names:
                    raise ValueError(
                        f"{spec['id']}: analysis sample order mismatch"
                    )
                tree_summaries.append(
                    _tree_summary(spec, tree, rows)
                )
                replicate_rows[spec["rep"]] = {
                    row["sample"]: row for row in rows
                }
                tree_ids.append(spec["id"])
                tree_count += 1

            level_rows = []
            for sample in names:
                replicate_by_rep = {}
                for rep in (1, 2, 3):
                    replicate_by_rep[rep] = replicate_rows[rep][sample]
                level_rows.append(
                    _aggregate_sample(
                        sg,
                        level,
                        sample,
                        reference,
                        known_evolution,
                        replicate_by_rep,
                        sg_evidence[sample],
                    )
                )
            sample_rows.extend(level_rows)
            level_summaries.append(
                _level_summary(sg, level, level_rows, tree_ids)
            )

    if _source_fingerprint() != sources:
        raise ValueError("assessment source changed during stability analysis")
    current, _ = ladder.collect_completed_specs(
        (lower, upper),
        gradient_dir=gradient_root,
        old_inputs=old,
    )
    if current != specs:
        raise ValueError("selected 47run inputs changed during analysis")
    for rows in provenance.values():
        for record in rows.values():
            if trees.sha256(Path(record["path"])) != record["sha256"]:
                raise ValueError(
                    f"reference input changed during analysis: {record['path']}"
                )

    focus_counts = Counter(
        reason
        for row in sample_rows
        for reason in row["focus_reasons"]
    )
    focus_samples = [
        row for row in sample_rows if row["focus_reasons"]
    ]
    output = {
        "name": name,
        "directory": str(output_dir),
        "json": str(output_dir / "stability.json"),
        "samples": str(output_dir / "samples.tsv"),
        "focus": str(output_dir / "focus.tsv"),
    }
    result = {
        "schema": "4dtv-sample-stability-v1",
        "status": "complete",
        "mode": (
            "sample-level tree-neighbour stability at two validated gradient "
            "levels; main K5/K10/evolution views retain the 50run reference "
            "semantics and a separate evolution-known view excludes selected "
            "unknown labels only from evolution comparisons"
        ),
        "levels": [lower, upper],
        "tree_count": tree_count,
        "sample_level_count": len(sample_rows),
        "output": output,
        "paths": {
            "base": str(root_base),
            "queue": str(queue_root),
            "gradient": str(gradient_root),
            "old_inputs": str(old),
            "evolution_evidence": str(
                root_base
                / "32run_v4_evolution_evidence/FastTree/samples.tsv"
            ),
        },
        "sources": sources,
        "state_at_collection": state,
        "input_checks": {
            "expected_labels": ladder._expected_labels((lower, upper)),
            "completed_labels": [spec["id"] for spec in specs],
            "missing_labels": [],
            "tree_leaf_sets_verified": True,
            "sample_counts": sample_counts,
            "reference_counts": reference_counts,
            "missing_tree_samples": [],
            "missing_evolution_evidence": [],
            "known_evolution_counts": known_counts,
            "original_alignments": original_alignments,
            "original_labels_verified": True,
            "tree_count": tree_count,
        },
        "method": {
            "neighbor_k": NEIGHBOR_K,
            "neighbor_graph": (
                "unit-edge undirected tree topology; every tip at or below "
                "the kth edge distance is retained, so neighbor_count can "
                "exceed the nominal k"
            ),
            "top_label": (
                "most frequent label among the real retained neighbour set; "
                "top is null when the highest label count ties; share uses "
                "the real denominator"
            ),
            "self_match": (
                "fraction of retained tree neighbours carrying the anchor's "
                "own label; denominator is the actual retained neighbour set"
            ),
            "random_controls": (
                "uniform controls without replacement, sized to each "
                "anchor's actual neighbour_count, seeded by "
                f"assess_4dtv_reference.seed_for({SEED}, sg, sample)"
            ),
            "pca_distance": (
                "raw Euclidean distance on PC1-PC10 between the anchor and "
                "its tree neighbours, compared with matched random controls; "
                "this is distinct from the 32run PC/Q top fields"
            ),
            "pcq_fields": (
                "selected fields copied from 32run samples.tsv; compared "
                "only with the evolution-known top and not recomputed"
            ),
            "raw_evolution": (
                "main evolution fields use labels as received, including "
                "unknown labels; the evolution-known view is the unknown-safe "
                "lens and is required for all cross-evidence comparisons"
            ),
        },
        "stability_rule": {
            "min_share": STABILITY_MIN_SHARE,
            "requirements": [
                "no top-label tie in any of the three replicates",
                "the same top label in all three replicates",
                "top share >= 0.60 in each replicate",
            ],
            "role": (
                "display rule only; not a statistical test, threshold for "
                "classification or claim about truth"
            ),
        },
        "evolution_known_rule": {
            "label_space": "evolution_classified",
            "exclude_label_prefixes": ["unsure", "corrected"],
            "exclude_labels": ["Other hexaploids"],
            "exclude_N_over_50pct": 1,
            "neighbor_policy": (
                "keep the same retained tree-neighbour set, then remove "
                "excluded labels only from the evolution comparison"
            ),
            "denominator": (
                "number of known evolution labels among the retained tree "
                "neighbours"
            ),
            "no_known_neighbors": (
                "no top or self-match; unknown labels are never counted as "
                "a mismatch"
            ),
            "anchor_self_match": (
                "requires both a known anchor and at least one known neighbour"
            ),
            "pcq_comparison": (
                "only for known anchors with a stable evolution-known top"
            ),
        },
        "limitations": (
            "Trees, K5/K10 clusters, evolution labels, PCA and Q share "
            "samples and derived information; all are related descriptive "
            "evidence, not independent or ground truth. The 32run PC/Q "
            "fields come from the 32run workflow with its own neighbour and "
            "exclusion settings and were not recomputed here. Stability flags "
            "are a transparent display rule, not a statistical test. K5/K10 "
            "cluster identifiers are subgenome-specific. "
        ),
        "level_summaries": level_summaries,
        "trees": tree_summaries,
        "focus": {
            "n": len(focus_samples),
            "by_reason": {
                reason: focus_counts.get(reason, 0)
                for reason in FOCUS_REASONS
            },
            "file": output["focus"],
        },
        "timing": {
            "assessment_wall_seconds": time.monotonic() - wall_start,
            "assessment_cpu_seconds": time.process_time() - cpu_start,
            "assessment_peak_rss_kib": resource.getrusage(
                resource.RUSAGE_SELF
            ).ru_maxrss,
        },
        "samples": sample_rows,
        "focus_samples": focus_samples,
    }
    return result


def _write_text(directory, name, text):
    data = text.encode("utf-8")
    fd = os.open(
        name,
        os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
        0o600,
        dir_fd=directory,
    )
    with os.fdopen(fd, "wb") as stream:
        stream.write(data)
        stream.flush()
        os.fsync(stream.fileno())


def write_result(result, *, queue_dir=None):
    """Create one exclusive result directory and write its three files."""
    queue_root = Path(QUEUE_DIR if queue_dir is None else queue_dir)
    output_dir = Path(result["output"]["directory"])
    if output_dir.parent.resolve() != queue_root.resolve():
        raise ValueError(
            "result directory is not directly inside the queue directory"
        )
    if output_dir.exists() or output_dir.is_symlink():
        raise FileExistsError(
            f"output directory already exists: {output_dir}"
        )
    summary = {
        key: value
        for key, value in result.items()
        if key not in ("samples", "focus_samples")
    }
    json_text = json.dumps(summary, indent=2, allow_nan=False) + "\n"
    sample_text = _tsv_text(result["samples"])
    focus_text = _tsv_text(result["focus_samples"])
    os.mkdir(output_dir, 0o700)
    door = os.open(
        output_dir,
        os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW,
    )
    try:
        _write_text(door, "stability.json", json_text)
        _write_text(door, "samples.tsv", sample_text)
        _write_text(door, "focus.tsv", focus_text)
    finally:
        os.close(door)


def _main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--levels",
        nargs=2,
        type=int,
        default=(20000, 50000),
        metavar=("LOW", "HIGH"),
        help="two allowed gradient levels (default: 20000 50000)",
    )
    args = parser.parse_args(argv)
    try:
        levels = _normalise_levels(args.levels)
    except ValueError as exc:
        parser.error(str(exc))
    os.nice(19)
    try:
        result = run_stability(levels)
        write_result(result)
    except (ValueError, FileExistsError, OSError) as exc:
        print(f"refusing to write: {exc}", file=sys.stderr)
        return 1
    print(
        json.dumps(
            {
                "status": "complete",
                "output": result["output"]["json"],
                "levels": result["levels"],
                "trees": result["tree_count"],
                "samples": len(result["samples"]),
                "focus": result["focus"]["n"],
            },
            separators=(",", ":"),
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())
