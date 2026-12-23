#!/usr/bin/env python3
"""Supplemental 4DTv assessment for two adjacent FastTree gradient levels.

The existing 50run queue waits for all 27 gradient trees before assessing a
stage.  This CLI instead requires exactly the nine completed trees at each of
two allowed levels, checks their markers, leaves, inputs and task metadata,
and writes one new result subdirectory under the real 50run queue.  It never
modifies an upstream tree or an existing queue result.
"""

from __future__ import annotations

import argparse
import json
import os
import resource
import statistics
import sys
import time
from datetime import datetime
from pathlib import Path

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

# The repository-local `scripts` package needs this explicit bootstrap when the
# file is executed as `python scripts/assess_4dtv_ladder.py`; keep it narrowly
# scoped rather than configuring a global import-path or lint override.
_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import numpy as np  # noqa: E402

from scripts import assess_4dtv_interim as interim  # noqa: E402
from scripts import assess_4dtv_queue as queue  # noqa: E402
from scripts import assess_4dtv_resolution as resolution  # noqa: E402
from scripts import assess_4dtv_trees as trees  # noqa: E402

BASE = trees.BASE
QUEUE_DIR = queue.QUEUE
GRADIENT_DIR = queue.GRADIENT
OLD_INPUTS = queue.OLD_INPUTS
SUBGENOMES = "ABD"
ALLOWED_LEVELS = ((20000, 50000), (50000, 100000))
SEED = 20261214
QUARTETS = 20000
SUPPORT_KIND = "fasttree_shlike"
UPSTREAM_SEED = 20261213


def _normalise_levels(levels):
    if len(levels) != 2:
        raise ValueError("exactly two levels are required")
    lower, upper = int(levels[0]), int(levels[1])
    if lower >= upper or (lower, upper) not in ALLOWED_LEVELS:
        raise ValueError(
            "levels must be 20000 50000 or 50000 100000 in ascending order"
        )
    return lower, upper


def _expected_labels(levels):
    lower, upper = _normalise_levels(levels)
    return [
        f"{sg}.{level}.r{rep}"
        for sg in SUBGENOMES
        for level in (lower, upper)
        for rep in (1, 2, 3)
    ]


def _split_label(label):
    sg, size, rep = label.split(".")
    return sg, int(size), int(rep.removeprefix("r"))


def _summary(values, worst):
    values = [value for value in values if value is not None]
    if not values:
        return {"median": None, "worst": None, "n": 0}
    return {
        "median": statistics.median(values),
        "worst": worst(values),
        "n": len(values),
    }


def _support_rate(summary):
    if not summary or not summary.get("total"):
        return None
    return summary["ge95"] / summary["total"]


def _directional_summary(pairs, level):
    result = {}
    for direction in ("a_to_b", "b_to_a"):
        coverage = [pair[f"{level}_{direction}"] for pair in pairs]
        result[direction] = {
            method: _summary(
                [row[method] / row["major"] for row in coverage if row["major"]],
                min,
            )
            for method in ("exact", "near")
        }
    return result


def collect_completed_specs(levels, *, gradient_dir=None, old_inputs=None):
    """Verify the selected completed FastTree tasks and return their specs.

    Missing trees/markers are detected before any tree is parsed.  Marker,
    state, input and timing provenance is then checked for every selected task.
    The returned second item describes the state snapshot used at collection
    time; the state file itself may still advance for unrelated 100k tasks.
    """
    lower, upper = _normalise_levels(levels)
    root = Path(GRADIENT_DIR if gradient_dir is None else gradient_dir)
    old = Path(OLD_INPUTS if old_inputs is None else old_inputs)
    labels = _expected_labels((lower, upper))

    missing = []
    for label in labels:
        tree = root / "engine/trees" / f"{label}.nwk"
        marker = Path(f"{tree}.ok")
        absent = []
        if not tree.is_file():
            absent.append("tree")
        if not marker.is_file():
            absent.append("marker")
        if absent:
            missing.append((label, absent))
    if missing:
        detail = "; ".join(
            f"{label} missing {'+'.join(absent)}" for label, absent in missing
        )
        raise ValueError(
            f"incomplete {lower}/{upper} ladder: {len(missing)} of "
            f"{len(labels)} trees are not complete ({detail})"
        )

    state_path = root / "engine/state/state.json"
    if not state_path.is_file():
        raise ValueError(f"missing 47run task state: {state_path}")
    state = json.loads(state_path.read_text(encoding="utf-8"))
    tasks = state.get("tasks")
    if not isinstance(tasks, dict):
        raise ValueError(f"invalid 47run task state: {state_path}")

    specs = []
    for label in labels:
        sg, size, rep = _split_label(label)
        tree = root / "engine/trees" / f"{label}.nwk"
        marker = Path(f"{tree}.ok")
        expected_input = queue.expected_input(
            "gradient", label, root, old_inputs=old
        )
        detail = json.loads(marker.read_text(encoding="utf-8"))
        if not isinstance(detail, dict):
            raise ValueError(f"invalid completion marker: {label}")
        output = detail.get("output")
        input_record = detail.get("input")
        validation = detail.get("validation")
        if not all(isinstance(value, dict) for value in (output, input_record, validation)):
            raise ValueError(f"invalid completion marker fields: {label}")
        if (
            detail.get("label") != label
            or detail.get("exit_code") != 0
            or detail.get("phase") != "gradient"
            or detail.get("sg") != sg
            or str(detail.get("size")) != str(size)
            or detail.get("rep") != rep
        ):
            raise ValueError(f"completion marker identity mismatch: {label}")
        if detail.get("seed") is not None and detail.get("seed") != UPSTREAM_SEED:
            raise ValueError(f"unexpected FastTree seed in marker: {label}")

        tree_hash = trees.sha256(tree)
        marker_hash = trees.sha256(marker)
        input_path = Path(input_record.get("path", ""))
        queue.validate_input_path(input_path, expected_input)
        if input_path != expected_input:
            raise ValueError(f"input path differs from expected task input: {label}")
        input_hash = trees.sha256(input_path)
        if (
            output.get("path") != str(tree)
            or output.get("sha256") != tree_hash
            or input_record.get("sha256") != input_hash
        ):
            raise ValueError(f"completion marker provenance mismatch: {label}")

        leaf_count = output.get("leaf_count")
        sequences = input_record.get("sequences")
        if (
            not isinstance(leaf_count, int)
            or leaf_count < 4
            or not isinstance(sequences, int)
            or sequences < 4
            or sequences != leaf_count
        ):
            raise ValueError(f"invalid sample counts in marker: {label}")
        for flag in ("exit_zero", "input_unchanged", "leaf_set_match", "log_complete"):
            if validation.get(flag) is not True:
                raise ValueError(f"completion marker validation failed: {label} ({flag})")
        if validation.get("errors") not in (None, []):
            raise ValueError(f"completion marker contains validation errors: {label}")

        task = tasks.get(label)
        if not isinstance(task, dict):
            raise ValueError(f"missing 47run task record: {label}")
        if (
            task.get("status") != "done"
            or task.get("output_sha256") != tree_hash
            or task.get("leaf_count") != leaf_count
        ):
            raise ValueError(f"47run state/provenance mismatch: {label}")

        task_log = Path(detail.get("task_log", ""))
        metadata = task_log.with_suffix(".meta.json")
        if (
            task_log.parent != root / "engine/logs"
            or not task_log.name.startswith(label + ".")
            or not metadata.is_file()
            or metadata.is_symlink()
        ):
            raise ValueError(f"missing task metadata: {label}")
        if task.get("meta") is not None and Path(task["meta"]) != metadata:
            raise ValueError(f"47run state metadata path mismatch: {label}")
        timing = queue.timing_metadata(metadata, label, tree, tree_hash)

        specs.append(
            {
                "subgenome": sg,
                "id": label,
                "path": str(tree),
                "alignment": str(expected_input),
                "support_scale": 1,
                "support_kind": "SH",
                "stage": "gradient",
                "level": size,
                "rep": rep,
                "tree_sha256": tree_hash,
                "marker": str(marker),
                "marker_label": label,
                "marker_sha256": marker_hash,
                "input_sha256": input_hash,
                "input_sequences": sequences,
                "marker_leaf_count": leaf_count,
                "metadata": str(metadata),
                "timing": timing,
                "fasttree_seed": detail.get("seed"),
            }
        )

    return specs, {
        "state_sha256": trees.sha256(state_path),
        "state_updated_at": state.get("updated_at"),
    }


def _pair_group(a_key, b_key, levels):
    _, a_size, a_rep = _split_label(a_key.split(":", 1)[1])
    _, b_size, b_rep = _split_label(b_key.split(":", 1)[1])
    if a_size == b_size:
        if a_rep == b_rep or a_size not in levels:
            raise ValueError(f"invalid within-level pair: {a_key} {b_key}")
        return f"within_{a_size}"
    if a_rep == b_rep and {a_size, b_size} == set(levels):
        return f"between_{min(a_size, b_size)}_{max(a_size, b_size)}_same_rep"
    raise ValueError(f"invalid ladder pair: {a_key} {b_key}")


def _group_levels(group, levels):
    if group.startswith("within_"):
        return (int(group.split("_", 1)[1]),)
    return tuple(levels)


def _group_order(levels):
    lower, upper = _normalise_levels(levels)
    return [
        f"within_{lower}",
        f"within_{upper}",
        f"between_{lower}_{upper}_same_rep",
    ]


def _tree_metrics_summary(rows):
    thresholds = [
        float(value)
        for value in resolution.SUPPORT_TYPES[SUPPORT_KIND]["thresholds"]
    ]
    collapsed = []
    for threshold in thresholds:
        entries = []
        for row in rows:
            entry = next(
                (
                    item
                    for item in row["collapsed_resolution"]
                    if abs(float(item["threshold"]) - threshold) < 1e-12
                ),
                None,
            )
            if entry is None:
                raise ValueError(f"missing collapsed resolution for {row['id']}")
            entries.append(entry)
        collapsed.append(
            {
                "threshold": threshold,
                "resolution": _summary(
                    [entry["resolution"] for entry in entries], min
                ),
                "retained_nontrivial_splits": _summary(
                    [entry["retained_nontrivial_splits"] for entry in entries], min
                ),
                "multifurcation_nodes": _summary(
                    [entry["multifurcation_nodes"] for entry in entries], max
                ),
                "max_degree": _summary(
                    [entry["max_degree"] for entry in entries], max
                ),
                "major100_retained_fraction": {
                    **_summary(
                        [entry["major100_retained_fraction"] for entry in entries],
                        min,
                    ),
                    # A tree with no major100 split has no retention denominator;
                    # report that absence explicitly instead of a synthetic 0.
                    "missing": sum(
                        entry["major100_retained_fraction"] is None
                        for entry in entries
                    ),
                    "total": len(entries),
                },
                "collapsed_edges": _summary(
                    [entry["collapsed_edges"] for entry in entries], max
                ),
                "insufficient_support": _summary(
                    [entry["insufficient_support"] for entry in entries], max
                ),
                "missing_support": _summary(
                    [entry["missing_support"] for entry in entries], max
                ),
            }
        )
    return {
        "trees": len(rows),
        "support_rates": {
            label: _summary(
                [row["support_rates"][label] for row in rows], min
            )
            for label in ("all", "major100", "major1pct")
        },
        "nonroot_polytomies": _summary(
            [row["nonroot_polytomies"] for row in rows], max
        ),
        "short_branches": {
            field: _summary([row[field] for row in rows], max)
            for field in (
                "missing_lengths",
                "negative_lengths",
                "zero_lengths",
                "near_zero_lengths",
            )
        },
        "collapsed_resolution": collapsed,
        "wall_seconds": {
            **_summary([row["wall_seconds"] for row in rows], max),
            "total": sum(row["wall_seconds"] for row in rows),
        },
    }


def _source_fingerprint():
    sources = queue.source_fingerprint()
    for path in (
        Path(__file__),
        Path(interim.__file__),
        Path(resolution.__file__),
    ):
        sources[str(path)] = trees.sha256(path)
    return sources


def analyse_ladder(specs, levels, *, base=None):
    """Return rows, comparisons, summaries and project-level decisions."""
    lower, upper = _normalise_levels(levels)
    root_base = Path(BASE if base is None else base)
    engine = trees.load_engine()
    rows = []
    pairs = []
    sample_counts = {}

    for sg in SUBGENOMES:
        original = root_base / f"17run_v4_nj_4dtv_tree/work/{sg}/{sg}.ml20k.fa"
        names = trees.alignment_names(original)
        sample_counts[sg] = len(names)
        quartets = engine._distinct_quartets(
            np.random.default_rng(SEED), len(names), QUARTETS
        )
        if len(quartets) != QUARTETS:
            raise ValueError(f"{sg}: quartet sample count mismatch")
        sg_specs = [spec for spec in specs if spec["subgenome"] == sg]
        if len(sg_specs) != 6:
            raise ValueError(f"{sg}: expected six selected trees")
        parsed = {}
        for spec in sg_specs:
            data, row = trees.describe_tree(engine, spec)
            if data.names != names:
                raise ValueError(f"{spec['id']}: leaves differ from original alignment")
            if (
                row["leaves"] != len(names)
                or spec["marker_leaf_count"] != len(names)
                or spec["input_sequences"] != len(names)
            ):
                raise ValueError(f"{spec['id']}: sample count mismatch")
            mapping = np.array(
                [data.name_to_node[name] for name in names], dtype=np.int64
            )
            parsed[f"gradient:{spec['id']}"] = (
                data,
                data.quartet_codes(mapping[quartets]),
            )
            collapse = resolution.assess_tree_file(spec["path"], SUPPORT_KIND)
            if collapse["leaves"] != len(names):
                raise ValueError(f"{spec['id']}: resolution leaf count mismatch")
            row.update(
                {
                    "level": spec["level"],
                    "rep": spec["rep"],
                    "path": spec["path"],
                    "sha256": spec["tree_sha256"],
                    "marker": spec["marker"],
                    "marker_sha256": spec["marker_sha256"],
                    "input": spec["alignment"],
                    "input_sha256": spec["input_sha256"],
                    "metadata": spec["metadata"],
                    "metadata_sha256": spec["timing"]["metadata_sha256"],
                    "wall_seconds": spec["timing"]["wall_seconds"],
                    "fasttree_seed": spec["fasttree_seed"],
                    "collapsed_resolution": collapse["collapsed"],
                    "support_rates": {
                        label: _support_rate(row.get(f"support_{label}"))
                        for label in ("all", "major100", "major1pct")
                    },
                }
            )
            rows.append(row)

        ids = {f"gradient:{spec['id']}" for spec in sg_specs}
        selected = queue.select_pairs(ids, "gradient")
        if len(selected) != 9:
            raise ValueError(f"{sg}: expected nine ladder pairs, got {len(selected)}")
        for a, b in selected:
            a_label = a.split(":", 1)[1]
            b_label = b.split(":", 1)[1]
            _, a_level, a_rep = _split_label(a_label)
            _, b_level, b_rep = _split_label(b_label)
            a_tree, a_codes = parsed[a]
            b_tree, b_codes = parsed[b]
            comparison = trees.compare_pair(a_tree, b_tree, a_codes, b_codes)
            if comparison["quartets_resolved_both"]:
                comparison["quartet_disagreement"] = (
                    comparison["quartets_disagree"]
                    / comparison["quartets_resolved_both"]
                )
            else:
                comparison["quartet_disagreement"] = None
            pairs.append(
                {
                    "subgenome": sg,
                    "a": a,
                    "b": b,
                    "a_tree_id": a_label,
                    "b_tree_id": b_label,
                    "a_level": a_level,
                    "b_level": b_level,
                    "a_rep": a_rep,
                    "b_rep": b_rep,
                    "group": _pair_group(a, b, (lower, upper)),
                    **comparison,
                }
            )

    if len(rows) != 18 or len(pairs) != 27:
        raise ValueError(
            f"expected 18 trees and 27 pairs, got {len(rows)} and {len(pairs)}"
        )
    group_order = _group_order((lower, upper))
    expected_counts = {
        group: sum(1 for pair in pairs if pair["group"] == group)
        for group in group_order
    }
    if expected_counts != {group_order[0]: 9, group_order[1]: 9, group_order[2]: 9}:
        raise ValueError(f"unexpected ladder pair counts: {expected_counts}")

    rows.sort(
        key=lambda row: (
            SUBGENOMES.index(row["subgenome"]),
            row["level"],
            row["rep"],
        )
    )
    pairs.sort(
        key=lambda pair: (
            SUBGENOMES.index(pair["subgenome"]),
            group_order.index(pair["group"]),
            pair["a"],
            pair["b"],
        )
    )

    decisions = []
    for sg in SUBGENOMES:
        for level in (lower, upper):
            decisions.append(
                {
                    "group": f"within_{level}",
                    **queue.judge_level(pairs, rows, sg, level),
                }
            )
    verdicts = {}
    for level in (lower, upper):
        relevant = [decision for decision in decisions if decision["size"] == level]
        verdicts[str(level)] = {
            "all_subgenomes_pass": all(decision["pass"] for decision in relevant),
            "failed_subgenomes": [
                decision["subgenome"]
                for decision in relevant
                if not decision["pass"]
            ],
        }

    summaries = []
    for sg in SUBGENOMES:
        for group in group_order:
            group_pairs = [
                pair
                for pair in pairs
                if pair["subgenome"] == sg and pair["group"] == group
            ]
            summary = {
                "subgenome": sg,
                "group": group,
                **interim.summarize(group_pairs),
                "major100_directional": _directional_summary(
                    group_pairs, "major100"
                ),
                "major1pct_directional": _directional_summary(
                    group_pairs, "major1pct"
                ),
                "tree_metrics_by_level": {
                    str(level): _tree_metrics_summary(
                        [
                            row
                            for row in rows
                            if row["subgenome"] == sg and row["level"] == level
                        ]
                    )
                    for level in _group_levels(group, (lower, upper))
                },
            }
            if group.startswith("within_"):
                summary["judgement"] = queue.judge_level(
                    group_pairs, rows, sg, int(group.split("_", 1)[1])
                )
            summaries.append(summary)

    overall_summaries = []
    for group in group_order:
        group_pairs = [pair for pair in pairs if pair["group"] == group]
        summary = {
            "subgenome": "ALL",
            "group": group,
            **interim.summarize(group_pairs),
            "major100_directional": _directional_summary(
                group_pairs, "major100"
            ),
            "major1pct_directional": _directional_summary(
                group_pairs, "major1pct"
            ),
            "tree_metrics_by_level": {
                str(level): _tree_metrics_summary(
                    [row for row in rows if row["level"] == level]
                )
                for level in _group_levels(group, (lower, upper))
            },
        }
        if group.startswith("within_"):
            level = int(group.split("_", 1)[1])
            summary["judgement_all_subgenomes"] = {
                "pass": verdicts[str(level)]["all_subgenomes_pass"],
                "failed_subgenomes": verdicts[str(level)]["failed_subgenomes"],
            }
        overall_summaries.append(summary)

    return {
        "seed": SEED,
        "quartets": QUARTETS,
        "quartet_sampling": (
            "independent draws with replacement; four distinct leaves per draw"
        ),
        "sample_counts": sample_counts,
        "trees": rows,
        "pairs": pairs,
        "judgements": decisions,
        "level_verdicts": verdicts,
        "summaries": summaries,
        "overall_summaries": overall_summaries,
    }


def _output_name(levels, now=None):
    lower, upper = _normalise_levels(levels)
    now = datetime.now().astimezone() if now is None else now
    return f"ladder-{lower}-{upper}-{now.strftime('%Y%m%dT%H%M%S')}"


def _upstream_wall_summary(rows, levels):
    return {
        "total": sum(row["wall_seconds"] for row in rows),
        "by_level": {
            str(level): {
                **_summary(
                    [
                        row["wall_seconds"]
                        for row in rows
                        if row["level"] == level
                    ],
                    max,
                )
            }
            for level in _normalise_levels(levels)
        },
    }


def run_ladder(
    levels,
    *,
    queue_dir=None,
    gradient_dir=None,
    old_inputs=None,
    base=None,
    now=None,
):
    """Compute the result but do not create the output directory."""
    lower, upper = _normalise_levels(levels)
    queue_root = Path(QUEUE_DIR if queue_dir is None else queue_dir)
    gradient_root = Path(GRADIENT_DIR if gradient_dir is None else gradient_dir)
    old = Path(OLD_INPUTS if old_inputs is None else old_inputs)
    if not queue_root.is_dir():
        raise ValueError(f"queue directory does not exist: {queue_root}")
    if not queue_root.is_absolute():
        raise ValueError(f"queue directory must be absolute: {queue_root}")
    name = _output_name((lower, upper), now)
    output_dir = queue_root / name
    if output_dir.exists() or output_dir.is_symlink():
        raise FileExistsError(f"output directory already exists: {output_dir}")

    wall_start, cpu_start = time.monotonic(), time.process_time()
    sources = _source_fingerprint()
    specs, state = collect_completed_specs(
        (lower, upper), gradient_dir=gradient_root, old_inputs=old
    )
    analysis = analyse_ladder(specs, (lower, upper), base=base)

    if _source_fingerprint() != sources:
        raise ValueError("assessment source changed during ladder analysis")
    current, _ = collect_completed_specs(
        (lower, upper), gradient_dir=gradient_root, old_inputs=old
    )
    if current != specs:
        raise ValueError("selected 47run inputs changed during ladder analysis")

    rows = analysis["trees"]
    wall = {
        "assessment_wall_seconds": time.monotonic() - wall_start,
        "assessment_cpu_seconds": time.process_time() - cpu_start,
        "assessment_peak_rss_kib": resource.getrusage(
            resource.RUSAGE_SELF
        ).ru_maxrss,
        "upstream_47run_wall_seconds": _upstream_wall_summary(
            rows, (lower, upper)
        ),
    }

    result = {
        "schema": "4dtv-ladder-v1",
        "status": "complete",
        "mode": (
            "two adjacent gradient levels; 27 gradient-only pairs "
            "(within-level replicate pairs plus same-rep cross-level pairs); "
            "baseline anchors excluded"
        ),
        "levels": [lower, upper],
        "output": {
            "name": name,
            "directory": str(output_dir),
            "json": str(output_dir / "ladder.json"),
        },
        "paths": {
            "base": str(Path(BASE if base is None else base)),
            "gradient": str(gradient_root),
            "old_inputs": str(old),
            "queue": str(queue_root),
        },
        "sources": sources,
        "state_at_collection": state,
        "input_checks": {
            "expected_labels": _expected_labels((lower, upper)),
            "completed_labels": [spec["id"] for spec in specs],
            "missing_labels": [],
            "markers_verified": True,
            "trees_verified": True,
            "input_paths_verified": True,
            "input_sha256_verified": True,
            "samples_verified": True,
            "timing_metadata_verified": True,
            "sample_counts": analysis["sample_counts"],
        },
        "thresholds": {
            "project_judge": {
                "source": "scripts/assess_4dtv_queue.py:judge_level",
                "direction": "exact >= 0.95 or near >= 0.99 for each direction",
                "direction_exact_min": 0.95,
                "direction_near_min": 0.99,
                "support_major100_rate_min": 0.90,
                "nonroot_polytomies_max": 0,
                "replicate_pairs_per_subgenome_level": 3,
                "support_records_per_subgenome_level": 3,
            },
            "resolution": {
                "support_type": SUPPORT_KIND,
                "thresholds": [
                    float(value)
                    for value in resolution.SUPPORT_TYPES[SUPPORT_KIND][
                        "thresholds"
                    ]
                ],
            },
        },
        "timing": wall,
        **analysis,
    }
    return result


def write_result(result, *, queue_dir=None):
    """Create the exclusive result subdirectory and write ``ladder.json``."""
    queue_root = Path(QUEUE_DIR if queue_dir is None else queue_dir)
    output_dir = Path(result["output"]["directory"])
    if output_dir.parent.resolve() != queue_root.resolve():
        raise ValueError("result directory is not directly inside the queue directory")
    if output_dir.exists() or output_dir.is_symlink():
        raise FileExistsError(f"output directory already exists: {output_dir}")
    os.mkdir(output_dir, 0o700)
    os.chmod(output_dir, 0o700)
    directory = os.open(
        output_dir, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW
    )
    try:
        fd = os.open(
            "ladder.json",
            os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
            0o600,
            dir_fd=directory,
        )
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            json.dump(result, stream, indent=2, allow_nan=False)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
    finally:
        os.close(directory)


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
        result = run_ladder(levels)
        write_result(result)
    except (ValueError, FileExistsError, OSError) as exc:
        print(f"refusing to write: {exc}", file=sys.stderr)
        return 1
    print(
        json.dumps(
            {
                "status": result["status"],
                "output": result["output"]["json"],
                "levels": result["levels"],
                "trees": len(result["trees"]),
                "pairs": len(result["pairs"]),
            },
            separators=(",", ":"),
        )
    )
    return 0


if __name__ == "__main__":
    sys.exit(_main())
