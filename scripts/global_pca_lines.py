#!/usr/bin/env python3
"""Draw PC1-PC20 parallel-coordinate panels for the 39run cohort."""

from __future__ import annotations

import os

for _key in (
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ.setdefault(_key, "1")
os.environ.setdefault("MPLBACKEND", "Agg")

import importlib.util
import sys
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.patches import Patch
from PIL import Image

BASE = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome")
SRC = Path("/data/home/tusr1/git/script/src/python")
OUT = BASE / "39run_global_history"
SCORE_DIR = BASE / "22run_v4_pca/info"
META = OUT / "samples.tsv"
SUBGENOMES = ("A", "B", "D")
PCS = tuple(f"PC{i}" for i in range(1, 21))
EXPECTED = {"A": 5470, "B": 5470, "D": 5270}
OUTPUTS = tuple(
    [OUT / f"pc20_{sg}_{mode}.png" for sg in SUBGENOMES for mode in ("raw", "scaled")]
    + [OUT / "pc20_label_colors.tsv", OUT / "pc20_pc_ranges.tsv"]
)

sys.path.insert(0, str(SRC))
from infra.utils.graph import (  # noqa: E402
    LEGEND_FONT_SIZE,
    TICK_FONT_SIZE,
    TITLE_FONT_SIZE,
    X_LABEL_FONT_SIZE,
    Y_LABEL_FONT_SIZE,
    padded_axis_limits,
    save_figure,
)


def load_palettes():
    path = SRC / "genetics/genomics/population/palettes.py"
    spec = importlib.util.spec_from_file_location("global_pca_palettes", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load palette module: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


PALETTES = load_palettes()


def check_targets():
    if not OUT.is_dir():
        raise FileNotFoundError(f"Output directory does not exist: {OUT}")
    existing = [str(path) for path in OUTPUTS if os.path.lexists(path)]
    if existing:
        raise FileExistsError("Refusing to overwrite: " + ", ".join(existing))


def load_metadata():
    frame = pd.read_csv(META, sep="\t", dtype=str, keep_default_na=False)
    needed = {"sample", "evolution_classified", *SUBGENOMES}
    missing = sorted(needed - set(frame.columns))
    if missing:
        raise ValueError(f"Metadata missing columns: {missing}")
    if not frame["sample"].is_unique:
        raise ValueError("Duplicate metadata sample")
    if (frame["sample"].str.strip() == "").any():
        raise ValueError("Empty metadata sample")
    for sg in SUBGENOMES:
        mask = frame[sg].str.strip() != "-"
        panel = frame.loc[mask]
        if len(panel) != EXPECTED[sg]:
            raise ValueError(
                f"{sg} panel has {len(panel)} samples; expected {EXPECTED[sg]}"
            )
        if len(panel["sample"].unique()) != len(panel):
            raise ValueError(f"{sg} panel has duplicate samples")
        if (panel["evolution_classified"].str.strip() == "").any():
            raise ValueError(f"{sg} panel has missing evolution_classified")
    return frame.set_index("sample", drop=False)


def load_scores(sg):
    path = SCORE_DIR / f"{sg}.pca.scores.tsv"
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    missing = sorted({"sample", *PCS} - set(frame.columns))
    if missing:
        raise ValueError(f"{sg} scores missing columns: {missing}")
    if not frame["sample"].is_unique:
        raise ValueError(f"{sg} scores have duplicate samples")
    if (frame["sample"].str.strip() == "").any():
        raise ValueError(f"{sg} scores have empty sample")
    if any((frame[pc].str.strip() == "").any() for pc in PCS):
        raise ValueError(f"{sg} scores have blank PC values")
    values = frame[list(PCS)].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    if not np.isfinite(values).all():
        raise ValueError(f"{sg} scores contain non-finite PC values")
    return frame["sample"].tolist(), values


def verify_panel(meta, sg, samples):
    panel = meta.loc[meta[sg].str.strip() != "-", "sample"]
    if set(panel) != set(samples):
        only_meta = sorted(set(panel) - set(samples))
        only_scores = sorted(set(samples) - set(panel))
        raise ValueError(
            f"{sg} panel/scores sample mismatch: meta_only={only_meta[:5]} "
            f"scores_only={only_scores[:5]}"
        )


def draw_parallel(sg, meta, samples, matrix, raw, path):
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
    if not np.isfinite(plot_values).all():
        raise RuntimeError(f"{sg} non-finite plot values")

    groups = {}
    for index, sample in enumerate(samples):
        raw_label = meta.loc[sample, "evolution_classified"]
        atlas_label = PALETTES.normalize_evolution_level(raw_label) or raw_label
        color = PALETTES.evolution_color(raw_label) or "#b3b3b3"
        group = groups.setdefault(atlas_label, {"color": color, "indices": []})
        group["indices"].append(index)
    ordered = sorted(
        groups.items(), key=lambda item: (-len(item[1]["indices"]), item[0])
    )

    fig, ax = plt.subplots(figsize=(22, 11))
    fig.patch.set_facecolor("#f2f2f2")
    ax.set_facecolor("#ededed")
    ax.set_axisbelow(True)
    ax.grid(True, which="major", axis="both", color="white", linewidth=1.1)
    for spine in ax.spines.values():
        spine.set_color("#8a8a8a")

    x_positions = np.arange(1, len(PCS) + 1, dtype=float)
    drawn = 0
    for order, (_, group) in enumerate(ordered):
        indices = np.asarray(group["indices"], dtype=int)
        group_values = plot_values[indices]
        segments = np.stack(
            (np.broadcast_to(x_positions, group_values.shape), group_values),
            axis=-1,
        )
        if segments.shape != (len(indices), len(PCS), 2):
            raise RuntimeError(f"{sg} wrong segment shape")
        if float(np.max(np.abs(segments[:, :, 1] - group_values))) > 1e-12:
            raise RuntimeError(f"{sg} segment value mismatch")
        collection = LineCollection(
            segments,
            colors=group["color"],
            linewidths=0.35,
            alpha=0.18,
            zorder=2 + order,
        )
        ax.add_collection(collection)
        drawn += len(indices)
    line_count = sum(
        len(collection.get_segments())
        for collection in ax.collections
        if isinstance(collection, LineCollection)
    )
    if drawn != len(samples) or line_count != len(samples):
        raise RuntimeError(
            f"{sg} drew {drawn} samples / {line_count} lines; expected {len(samples)}"
        )

    ax.set_xlim(0.65, len(PCS) + 0.35)
    ax.set_xticks(x_positions)
    ax.set_xticklabels(PCS, fontsize=TICK_FONT_SIZE)
    ax.set_xlabel("Principal component", fontsize=X_LABEL_FONT_SIZE)
    ax.set_ylabel(y_label, fontsize=Y_LABEL_FONT_SIZE)
    ax.tick_params(axis="both", labelsize=TICK_FONT_SIZE)
    if raw:
        low, high = padded_axis_limits(matrix.ravel())
        ax.set_ylim(low, high)
    else:
        ax.set_ylim(0.0, 1.0)

    handles = [
        Patch(
            facecolor=group["color"],
            edgecolor="none",
            label=f"{label} (n={len(group['indices'])})",
        )
        for label, group in ordered
    ]
    legend = ax.legend(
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
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    legend_box = legend.get_window_extent(renderer)
    fig_box = fig.bbox
    legend_inside = (
        fig_box.x0 <= legend_box.x0 and legend_box.x1 <= fig_box.x1
        and fig_box.y0 <= legend_box.y0 and legend_box.y1 <= fig_box.y1
    )
    if not legend_inside:
        raise RuntimeError(
            f"{sg} {mode_title}: legend outside figure {legend_box} vs {fig_box}"
        )
    with path.open("xb") as handle:
        save_figure(
            fig,
            handle,
            dpi=300,
            bbox_inches="tight",
            pad_inches=0.2,
            facecolor=fig.get_facecolor(),
            format="png",
            pdf=False,
        )
    plt.close(fig)
    with Image.open(path) as image:
        width, height = image.size
        dpi_info = image.info.get("dpi")
    if width <= 0 or height <= 0:
        raise RuntimeError(f"{sg} {mode_title}: invalid image size")
    if dpi_info is not None and abs(float(dpi_info[0]) - 300) >= 1:
        raise RuntimeError(f"{sg} {mode_title}: unexpected dpi {dpi_info}")
    return {
        "path": str(path),
        "bytes": path.stat().st_size,
        "width": width,
        "height": height,
        "lines": line_count,
        "groups": len(ordered),
        "legend_inside": legend_inside,
        "dpi": float(dpi_info[0]) if dpi_info else None,
    }


def write_tsv(frame, path):
    with path.open("x", newline="", encoding="utf8") as handle:
        frame.to_csv(handle, sep="\t", index=False, float_format="%.12g")


def main():
    check_targets()
    meta = load_metadata()
    score_data = {}
    range_rows = []
    color_rows = []
    for sg in SUBGENOMES:
        samples, matrix = load_scores(sg)
        verify_panel(meta, sg, samples)
        score_data[sg] = (samples, matrix)
        mins = matrix.min(axis=0)
        maxs = matrix.max(axis=0)
        for column, pc in enumerate(PCS):
            range_rows.append({
                "subgenome": sg,
                "pc": pc,
                "n_samples": len(samples),
                "raw_min": float(mins[column]),
                "raw_max": float(maxs[column]),
                "raw_range": float(maxs[column] - mins[column]),
                "scaled_min": 0.0,
                "scaled_max": 1.0,
            })
        raw_counts = Counter(
            meta.loc[sample, "evolution_classified"] for sample in samples
        )
        atlas_counts = Counter()
        info = {}
        for raw_label, count in raw_counts.items():
            atlas_label = PALETTES.normalize_evolution_level(raw_label) or raw_label
            color = PALETTES.evolution_color(raw_label)
            exception = ""
            if color is None:
                color = "#b3b3b3"
                exception = "fallback_color"
            elif atlas_label != raw_label:
                exception = f"normalized_to_{atlas_label}"
            atlas_counts[atlas_label] += count
            info[raw_label] = (atlas_label, color, exception)
        for raw_label in sorted(raw_counts):
            atlas_label, color, exception = info[raw_label]
            color_rows.append({
                "subgenome": sg,
                "evolution_classified": raw_label,
                "atlas_label": atlas_label,
                "color": color,
                "n_samples": raw_counts[raw_label],
                "legend_n_samples": atlas_counts[atlas_label],
                "color_exception": exception,
            })

    summaries = []
    for sg in SUBGENOMES:
        samples, matrix = score_data[sg]
        for mode in ("raw", "scaled"):
            summary = draw_parallel(
                sg, meta, samples, matrix, mode == "raw",
                OUT / f"pc20_{sg}_{mode}.png",
            )
            summaries.append(summary)
            print(
                f"CHECK {sg} {mode}: samples={len(samples)} "
                f"lines={summary['lines']} groups={summary['groups']} "
                f"legend_inside={summary['legend_inside']} "
                f"size={summary['width']}x{summary['height']} "
                f"dpi={summary['dpi']}"
            )
    write_tsv(pd.DataFrame(range_rows), OUT / "pc20_pc_ranges.tsv")
    write_tsv(pd.DataFrame(color_rows), OUT / "pc20_label_colors.tsv")
    missing = [str(path) for path in OUTPUTS if not path.is_file()]
    if missing:
        raise RuntimeError(f"Missing outputs: {missing}")
    print(f"CHECK outputs: {len(OUTPUTS)} files complete")


if __name__ == "__main__":
    main()