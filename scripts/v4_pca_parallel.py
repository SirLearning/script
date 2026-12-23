#!/usr/bin/env python3
"""Draw per-sample 20-axis PCA parallel-coordinate panels for v4 A/B/D.

Inputs are read from the fixed v4 run tree.  The script refuses to overwrite
existing outputs and writes only the requested 43run output directory.
"""

from __future__ import annotations

import csv
import importlib.util
import os
import sys
from collections import Counter
from pathlib import Path

for _key in (
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ.setdefault(_key, "1")
os.environ.setdefault("MPLBACKEND", "Agg")

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Patch
from PIL import Image

BASE = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome")
SRC = Path("/data/home/tusr1/git/script/src/python")
OUT = BASE / "43run_v4_pca_parallel"
SCORE_DIR = BASE / "22run_v4_pca/info"
META = BASE / "16run_v3_meta_refresh/info/v3.4dtv.sample.popstruct.meta.tsv"
COMPOSITE = BASE / "20run_v4_composites"
SUBGENOMES = ("A", "B", "D")
PCS = tuple(f"PC{i}" for i in range(1, 21))

sys.path.insert(0, str(SRC))
from infra.utils.graph import (  # noqa: E402
    LEGEND_FONT_SIZE,
    TICK_FONT_SIZE,
    TITLE_FONT_SIZE,
    X_LABEL_FONT_SIZE,
    Y_LABEL_FONT_SIZE,
)


def load_palettes():
    """Load the shared palette module without importing the whole population package."""
    path = SRC / "genetics/genomics/population/palettes.py"
    spec = importlib.util.spec_from_file_location("v4_pca_parallel_palettes", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load palette module: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


PALETTES = load_palettes()


def read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(newline="", encoding="utf8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"Missing header: {path}")
        fields = list(reader.fieldnames)
        rows = list(reader)
    return fields, rows


def load_metadata() -> dict[str, str]:
    fields, rows = read_tsv(META)
    needed = {"sample", "evolution_classified"}
    missing = sorted(needed - set(fields))
    if missing:
        raise ValueError(f"Metadata missing columns: {missing}")
    labels: dict[str, str] = {}
    for row in rows:
        sample = row["sample"].strip()
        label = row["evolution_classified"].strip()
        if not sample or not label:
            raise ValueError(f"Empty sample or evolution_classified: {row!r}")
        if sample in labels:
            raise ValueError(f"Duplicate metadata sample: {sample}")
        labels[sample] = label
    return labels


def load_scores(sg: str) -> tuple[list[str], np.ndarray]:
    path = SCORE_DIR / f"{sg}.pca.scores.tsv"
    fields, rows = read_tsv(path)
    missing = sorted(set(("sample", *PCS)) - set(fields))
    if missing:
        raise ValueError(f"{sg} scores missing columns: {missing}")
    samples: list[str] = []
    values: list[list[float]] = []
    seen: set[str] = set()
    for row in rows:
        sample = row["sample"].strip()
        if not sample or sample in seen:
            raise ValueError(f"Empty or duplicate {sg} score sample: {sample!r}")
        seen.add(sample)
        vals = []
        for pc in PCS:
            text = row[pc].strip()
            if not text:
                raise ValueError(f"{sg} {sample} missing {pc}")
            value = float(text)
            if not np.isfinite(value):
                raise ValueError(f"{sg} {sample} non-finite {pc}: {text}")
            vals.append(value)
        samples.append(sample)
        values.append(vals)
    matrix = np.asarray(values, dtype=float)
    if matrix.shape != (len(samples), len(PCS)):
        raise ValueError(f"Unexpected {sg} score shape: {matrix.shape}")
    return samples, matrix


def check_k10_samples(sg: str, samples: list[str]) -> None:
    """Require the score sample set to equal both K10 composite sample tables."""
    tip_path = (
        COMPOSITE
        / "plots/k10"
        / f"v4.4dtv.{sg}_fasttree.composite.k10.tips.tsv"
    )
    q_path = COMPOSITE / "info" / f"{sg}.common.admixture.k10.Q.tsv"
    for label, path in (("tips", tip_path), ("Q", q_path)):
        fields, rows = read_tsv(path)
        if "sample" not in fields:
            raise ValueError(f"{path} has no sample column")
        ids = [row["sample"].strip() for row in rows]
        if len(ids) != len(set(ids)):
            raise ValueError(f"Duplicate {sg} K10 {label} samples")
        if set(ids) != set(samples):
            raise ValueError(
                f"{sg} scores differ from K10 {label}: "
                f"{len(set(samples) - set(ids))} only scores, "
                f"{len(set(ids) - set(samples))} only {label}"
            )


def draw_parallel(
    sg: str,
    labels_by_sample: dict[str, str],
    samples: list[str],
    matrix: np.ndarray,
    raw: bool,
    path: Path,
) -> dict:
    if raw:
        plot_values = matrix
        mode_title = "raw PC scores"
        y_label = "PC score (original values)"
    else:
        mins = matrix.min(axis=0)
        spans = matrix.max(axis=0) - mins
        if np.any(spans <= 0):
            raise ValueError(f"{sg} has a zero-span PC column")
        plot_values = (matrix - mins) / spans
        mode_title = "scaled per PC (0-1)"
        y_label = "Scaled PC score (0-1 per PC)"

    groups: dict[str, dict] = {}
    for index, sample in enumerate(samples):
        raw_label = labels_by_sample[sample]
        atlas_label = PALETTES.normalize_evolution_level(raw_label) or raw_label
        color = PALETTES.evolution_color(raw_label)
        exception = ""
        if color is None:
            exception = "fallback_color"
        elif atlas_label != raw_label:
            exception = f"normalized_to_{atlas_label}"
        if color is None:
            color = "#b3b3b3"
        group = groups.setdefault(
            atlas_label,
            {"label": atlas_label, "color": color, "indices": [], "exceptions": set()},
        )
        group["indices"].append(index)
        if exception:
            group["exceptions"].add(exception)
    ordered = sorted(groups.values(), key=lambda item: (-len(item["indices"]), item["label"]))

    fig, ax = plt.subplots(figsize=(22, 11))
    fig.patch.set_facecolor("#f2f2f2")
    ax.set_facecolor("#ededed")
    ax.set_axisbelow(True)
    ax.grid(True, which="major", axis="both", color="white", linewidth=1.1)
    for spine in ax.spines.values():
        spine.set_color("#8a8a8a")

    x_positions = np.arange(1, len(PCS) + 1, dtype=float)
    drawn = 0
    max_error = 0.0
    for order, group in enumerate(ordered):
        indices = np.asarray(group["indices"], dtype=int)
        group_values = plot_values[indices]
        segments = np.stack(
            (
                np.broadcast_to(x_positions, group_values.shape),
                group_values,
            ),
            axis=-1,
        )
        if segments.shape != (len(indices), len(PCS), 2):
            raise RuntimeError(f"{sg} wrong segment shape for {group['label']}")
        expected = plot_values[indices]
        error = float(np.max(np.abs(segments[:, :, 1] - expected))) if len(indices) else 0.0
        if error > 1e-12:
            raise RuntimeError(f"{sg} segment value error {error}")
        max_error = max(max_error, error)
        collection = LineCollection(
            segments,
            colors=group["color"],
            linewidths=0.35,
            alpha=0.18,
            zorder=2 + order,
        )
        ax.add_collection(collection)
        drawn += len(indices)
    if drawn != len(samples):
        raise RuntimeError(f"{sg} drew {drawn} of {len(samples)} sample lines")

    ax.set_xlim(0.65, 20.35)
    ax.set_xticks(x_positions)
    ax.set_xticklabels(PCS, fontsize=TICK_FONT_SIZE)
    ax.set_xlabel("Principal component", fontsize=X_LABEL_FONT_SIZE)
    ax.set_ylabel(y_label, fontsize=Y_LABEL_FONT_SIZE)
    ax.tick_params(axis="both", labelsize=TICK_FONT_SIZE)
    if raw:
        low = float(matrix.min())
        high = float(matrix.max())
        pad = (high - low) * 0.04 if high > low else 1.0
        ax.set_ylim(low - pad, high + pad)
    else:
        ax.set_ylim(0.0, 1.0)

    handles = [
        Patch(
            facecolor=group["color"],
            edgecolor="none",
            label=f"{group['label']} (n={len(group['indices'])})",
        )
        for group in ordered
    ]
    ax.legend(
        handles=handles,
        title="Evolution class (n samples)",
        loc="upper left",
        bbox_to_anchor=(1.01, 1.0),
        borderaxespad=0.0,
        frameon=False,
        fontsize=min(LEGEND_FONT_SIZE, 10),
        title_fontsize=11,
        labelspacing=0.35,
        handlelength=1.2,
        handletextpad=0.4,
    )
    ax.set_title(
        f"{sg} subgenome — PCA parallel coordinates ({mode_title}, n={len(samples)})",
        fontsize=TITLE_FONT_SIZE,
    )
    fig.subplots_adjust(left=0.06, right=0.78, top=0.93, bottom=0.09)
    fig.savefig(path, dpi=300, bbox_inches="tight", pad_inches=0.2, facecolor=fig.get_facecolor())
    plt.close(fig)

    with Image.open(path) as image:
        width, height = image.size
    return {
        "path": path,
        "bytes": path.stat().st_size,
        "width": width,
        "height": height,
        "lines": drawn,
        "max_error": max_error,
        "groups": len(ordered),
    }


def write_tsvs(rows: list[dict], ranges: list[dict]) -> None:
    range_path = OUT / "v4.4dtv.pca_parallel.pc_ranges.tsv"
    label_path = OUT / "v4.4dtv.pca_parallel.label_colors.tsv"
    range_fields = [
        "sg",
        "pc",
        "n_samples",
        "raw_min",
        "raw_max",
        "raw_range",
        "scaled_min",
        "scaled_max",
    ]
    label_fields = [
        "sg",
        "evolution_classified",
        "atlas_label",
        "color",
        "n_samples",
        "legend_n_samples",
        "color_exception",
    ]
    with range_path.open("x", newline="", encoding="utf8") as handle:
        writer = csv.DictWriter(handle, fieldnames=range_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(ranges)
    with label_path.open("x", newline="", encoding="utf8") as handle:
        writer = csv.DictWriter(handle, fieldnames=label_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    if not OUT.is_dir():
        raise FileNotFoundError(f"Output directory does not exist: {OUT}")
    expected = [
        OUT / f"v4.4dtv.{sg}.pca_parallel.{mode}.png"
        for sg in SUBGENOMES
        for mode in ("raw", "scaled")
    ]
    expected += [
        OUT / "v4.4dtv.pca_parallel.pc_ranges.tsv",
        OUT / "v4.4dtv.pca_parallel.label_colors.tsv",
    ]
    existing = [path for path in expected if path.exists()]
    if existing:
        raise FileExistsError("Refusing to overwrite: " + ", ".join(map(str, existing)))

    labels_by_sample = load_metadata()
    score_data = {}
    for sg in SUBGENOMES:
        samples, matrix = load_scores(sg)
        check_k10_samples(sg, samples)
        missing_labels = [sample for sample in samples if sample not in labels_by_sample]
        if missing_labels:
            raise ValueError(f"{sg} missing meta labels: {missing_labels[:5]}")
        score_data[sg] = (samples, matrix)
        print(
            f"CHECK {sg}: samples={len(samples)} PC1-PC20 finite="
            f"{bool(np.isfinite(matrix).all())} K10=tips+Q match"
        )

    range_rows: list[dict] = []
    label_rows: list[dict] = []
    summaries: list[dict] = []
    for sg in SUBGENOMES:
        samples, matrix = score_data[sg]
        mins = matrix.min(axis=0)
        maxs = matrix.max(axis=0)
        for column, pc in enumerate(PCS):
            range_rows.append(
                {
                    "sg": sg,
                    "pc": pc,
                    "n_samples": len(samples),
                    "raw_min": f"{mins[column]:.10g}",
                    "raw_max": f"{maxs[column]:.10g}",
                    "raw_range": f"{maxs[column] - mins[column]:.10g}",
                    "scaled_min": "0",
                    "scaled_max": "1",
                }
            )
        raw_counts = Counter(labels_by_sample[sample] for sample in samples)
        atlas_counts: Counter = Counter()
        raw_to_info: dict[str, tuple[str, str, str]] = {}
        for raw_label, count in raw_counts.items():
            atlas_label = PALETTES.normalize_evolution_level(raw_label) or raw_label
            color = PALETTES.evolution_color(raw_label)
            exception = ""
            if color is None:
                exception = "fallback_color"
                color = "#b3b3b3"
            elif atlas_label != raw_label:
                exception = f"normalized_to_{atlas_label}"
            atlas_counts[atlas_label] += count
            raw_to_info[raw_label] = (atlas_label, color, exception)
        for raw_label in sorted(raw_counts):
            atlas_label, color, exception = raw_to_info[raw_label]
            label_rows.append(
                {
                    "sg": sg,
                    "evolution_classified": raw_label,
                    "atlas_label": atlas_label,
                    "color": color,
                    "n_samples": raw_counts[raw_label],
                    "legend_n_samples": atlas_counts[atlas_label],
                    "color_exception": exception,
                }
            )
        for mode in ("raw", "scaled"):
            path = OUT / f"v4.4dtv.{sg}.pca_parallel.{mode}.png"
            summary = draw_parallel(
                sg, labels_by_sample, samples, matrix, raw=(mode == "raw"), path=path
            )
            summary["sg"] = sg
            summary["mode"] = mode
            summaries.append(summary)

    write_tsvs(label_rows, range_rows)
    print("FILES:")
    for summary in summaries:
        print(
            f"  {summary['sg']} {summary['mode']}: {summary['bytes']} bytes, "
            f"{summary['width']}x{summary['height']} px, "
            f"lines={summary['lines']}, groups={summary['groups']}, "
            f"max_line_error={summary['max_error']:.3g}, path={summary['path']}"
        )
    for path in expected:
        print(f"  {path.stat().st_size} bytes {path}")


if __name__ == "__main__":
    main()
