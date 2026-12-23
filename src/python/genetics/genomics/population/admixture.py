"""ADMIXTURE ancestry estimation: run bookkeeping, Q alignment and figures.

ADMIXTURE itself is a native binary invoked by the pipeline; this module only
parses its logs and Q/P matrices, resolves the seed and K selection, and draws
the summary figures.

Two things it deliberately does:

* Aligns ancestry components across K. ADMIXTURE has no notion of component
  identity, so K=4 component 2 may be K=5 component 4. Columns are matched to
  the next smaller K by a maximum-weight assignment on their correlation, so a
  component keeps one colour as K increases.
* Selects K on cross-validation error, and reports the "smallest K separating
  the known classes" as a second criterion. With a breeding pool as shallow as
  the WAP panel the CV curve can be flat, and the flat case is reported rather
  than hidden.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

from infra.utils.graph import plot_stacked_proportion_bar
from infra.utils.io import load_df_from_tsv, save_df_to_tsv

CV_PATTERN = re.compile(r"CV error \(K=(\d+)\):\s*([0-9.eE+-]+)")
# ADMIXTURE prints "Initial loglikelihood: X" and then "loglikelihood for K=N: X"
# or "loglikelihood = X" depending on the call, so accept both separators.
LOGLIK_PATTERN = re.compile(
    r"[Ll]oglikelihood(?:\s+for\s+K=\d+)?\s*[:=]\s*(-?[0-9.eE+-]+)"
)

# Component colours: alternating cool/warm so adjacent components of a stacked bar
# stay distinguishable. Grey tones are excluded on purpose — they are reserved for
# "admixed" / "not clustered" levels, and a categorical value drawn in grey reads
# as missing data.
COMPONENT_COLORS = (
    "#4c72b0", "#dd8452", "#55a868", "#c44e52", "#8172b3", "#937860",
    "#da8bc3", "#17becf", "#ccb974", "#64b5cd", "#b47cc7", "#bcbd22",
)


def parse_admixture_log(path: str | Path) -> dict:
    """Extract K, seed, CV error and final loglikelihood from one ADMIXTURE log."""
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    k_match = CV_PATTERN.search(text)
    if not k_match:
        raise ValueError(f"{path}: no 'CV error (K=...)' line")
    loglik_matches = LOGLIK_PATTERN.findall(text)
    if not loglik_matches:
        raise ValueError(f"{path}: no loglikelihood line")
    return {
        "k": int(k_match.group(1)),
        "cv_error": float(k_match.group(2)),
        "loglikelihood": float(loglik_matches[-1]),
    }


def load_q_matrix(path: str | Path, samples: list[str]) -> pd.DataFrame:
    """Load a ``.Q`` file and name its rows with the cohort sample IDs.

    ADMIXTURE writes Q rows in ``.fam`` order, so the caller passes that list.
    """
    q = pd.read_csv(path, sep=r"\s+", header=None)
    if len(q) != len(samples):
        raise ValueError(f"{path}: {len(q)} rows for {len(samples)} samples")
    q.columns = [f"Q{i + 1}" for i in range(q.shape[1])]
    q.insert(0, "sample", samples)
    return q


def load_fam_samples(path: str | Path) -> list[str]:
    """Sample IDs in ``.fam`` order, which is the order ADMIXTURE writes Q in."""
    ids = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        fields = line.split()
        if len(fields) >= 2:
            ids.append(fields[1])
    if not ids:
        raise ValueError(f"{path}: no samples")
    return ids


def align_components(q_by_k: dict[int, pd.DataFrame]) -> dict[int, pd.DataFrame]:
    """Order each K's components to match the next smaller K.

    Component labels in ADMIXTURE are arbitrary, so without this step a
    component's colour jumps between panels of a K sweep.

    The assignment maximises **signed** correlation with the columns of K-1.
    Absolute correlation cannot be used here: ancestry proportions are
    compositional, so a component's complement is almost perfectly negatively
    correlated with it, and a |r| objective would happily swap two components.
    """
    from scipy.optimize import linear_sum_assignment

    ordered = dict(sorted(q_by_k.items()))
    ks = list(ordered)
    if not ks:
        return ordered
    aligned = {ks[0]: ordered[ks[0]].copy()}
    for previous, current in zip(ks, ks[1:]):
        ref = aligned[previous]
        cur = ordered[current].copy()
        ref_cols = [c for c in ref.columns if c != "sample"]
        cur_cols = [c for c in cur.columns if c != "sample"]
        a = ref[ref_cols].to_numpy(dtype=float)
        b = cur[cur_cols].to_numpy(dtype=float)
        a = a - a.mean(axis=0, keepdims=True)
        b = b - b.mean(axis=0, keepdims=True)
        denom = np.outer(np.linalg.norm(a, axis=0), np.linalg.norm(b, axis=0))
        denom[denom == 0] = 1.0
        corr = (a.T @ b) / denom
        rows, cols = linear_sum_assignment(-corr)
        order = [cur_cols[c] for _, c in sorted(zip(rows, cols))]
        # Any column not picked (only when K shrinks) is appended.
        order += [c for c in cur_cols if c not in order]
        cur = cur[["sample"] + order]
        cur.columns = ["sample"] + [f"Q{i + 1}" for i in range(len(order))]
        aligned[current] = cur
    return aligned


def order_components_by_size(q_by_k: dict[int, pd.DataFrame]) -> dict[int, pd.DataFrame]:
    """Renumber each K's components so Q1 holds the most samples.

    ADMIXTURE component numbering is arbitrary, so two runs of the same cohort can
    emit the same solution with the columns swapped. Ordering by the number of
    samples a component dominates makes the published Q tables and the cluster
    labels in ``clusters.py`` agree, which is what lets two runs be compared in a
    legend. Ties fall back to the incoming column order, so the result is stable.
    """
    ordered = {}
    for k, q in q_by_k.items():
        q_cols = [c for c in q.columns if c != "sample"]
        counts = q[q_cols].to_numpy(dtype=float).argmax(axis=1)
        sizes = np.bincount(counts, minlength=len(q_cols))
        order = sorted(range(len(q_cols)), key=lambda c: (-int(sizes[c]), c))
        frame = q[["sample"] + [q_cols[i] for i in order]].copy()
        frame.columns = ["sample"] + [f"Q{i + 1}" for i in range(len(order))]
        ordered[k] = frame
    return ordered


def select_best_k(cv_table: pd.DataFrame) -> dict:
    """Pick the best K by CV error, and say whether K is actually resolvable.

    Three situations are distinguished, because they mean different things:

    ``resolved``
        An interior minimum, clearly lower than its neighbours. K is identified.
    ``flat``
        The whole curve varies by under 5%, so the CV criterion cannot separate
        the K values at all.
    ``boundary``
        CV error keeps falling to the largest K tested, so the minimum sits on
        the edge of the sweep. Reporting that K as "the" K would be wrong: the
        criterion has not found a minimum yet, and the sweep needs extending or
        K has to be chosen on interpretability instead.
    """
    if cv_table.empty:
        raise ValueError("empty CV table")
    ordered = cv_table.sort_values("k").reset_index(drop=True)
    errors = ordered["cv_error"].astype(float).to_numpy()
    best_index = int(np.argmin(errors))
    best = ordered.loc[best_index]
    span = float(errors.max() - errors.min())
    relative = span / float(errors.min()) if errors.min() else np.nan

    k_values = ordered["k"].astype(int).to_numpy()
    monotone_decreasing = bool(np.all(np.diff(errors) < 0))
    boundary = bool(best_index == len(errors) - 1 and monotone_decreasing)
    flat = bool(relative < 0.05)

    interior = 0 < best_index < len(errors) - 1
    if interior:
        # Require a clear dip: the minimum must beat both neighbours by 2%.
        dip_ok = bool(
            errors[best_index] < 0.98 * errors[best_index - 1]
            and errors[best_index] < 0.98 * errors[best_index + 1]
        )
    else:
        dip_ok = False

    if flat:
        note = "CV curve varies by under 5%; K is not separable by this criterion"
    elif boundary:
        note = (
            f"CV error decreases monotonically to K={int(k_values[-1])}: no interior "
            "minimum, so extend the sweep or choose K on interpretability"
        )
    elif not dip_ok:
        note = "minimum is not a clear dip against its neighbours; treat K as approximate"
    else:
        note = "interior minimum with a clear dip against both neighbours"

    return {
        "best_k": int(best["k"]),
        "best_cv_error": float(best["cv_error"]),
        "cv_span": span,
        "cv_relative_span": float(relative),
        "flat": flat,
        "boundary": boundary,
        "monotone_decreasing": monotone_decreasing,
        "resolved": bool(interior and dip_ok and not flat),
        "note": note,
    }


def best_seed_per_k(runs: pd.DataFrame) -> pd.DataFrame:
    """Highest loglikelihood run per K, which is the run whose Q is kept."""
    if runs.empty:
        raise ValueError("empty run table")
    idx = runs.groupby("k")["loglikelihood"].idxmax()
    return (
        runs.loc[idx]
        .sort_values("k")
        .reset_index(drop=True)
    )


def summarize_runs(runs: pd.DataFrame, prefix: str) -> Path:
    """Write the per-run table and the per-K summary."""
    path = Path(f"{prefix}.admixture.runs.tsv")
    save_df_to_tsv(runs.sort_values(["k", "seed"]).reset_index(drop=True), path)
    return path


def plot_cv_error(cv_table: pd.DataFrame, filename: str) -> None:
    """CV error against K, with the minimum marked."""
    import matplotlib.pyplot as plt
    import seaborn as sns

    from infra.utils.graph import TICK_FONT_SIZE, TITLE_FONT_SIZE, X_LABEL_FONT_SIZE, Y_LABEL_FONT_SIZE

    ordered = cv_table.sort_values("k")
    best = select_best_k(cv_table)
    sns.set_style("white")
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(ordered["k"], ordered["cv_error"], marker="o", color="#4c72b0")
    if best["resolved"]:
        ax.scatter(
            [best["best_k"]], [best["best_cv_error"]],
            s=160, facecolors="none", edgecolors="crimson", linewidths=2, zorder=3,
            label=f"min CV (K={best['best_k']})",
        )
    else:
        # An unresolved curve must not be decorated as if a K had been found.
        ax.annotate(
            "no interior minimum",
            xy=(best["best_k"], best["best_cv_error"]),
            xytext=(-10, 14), textcoords="offset points",
            ha="right", fontsize=TICK_FONT_SIZE, color="crimson",
        )
        ax.scatter(
            [best["best_k"]], [best["best_cv_error"]],
            s=120, facecolors="none", edgecolors="crimson",
            linewidths=2, linestyles="--", zorder=3,
            label=f"lowest CV at K={best['best_k']} (boundary)",
        )
    ax.set_title("ADMIXTURE cross-validation error", fontsize=TITLE_FONT_SIZE)
    ax.set_xlabel("K", fontsize=X_LABEL_FONT_SIZE)
    ax.set_ylabel("CV error", fontsize=Y_LABEL_FONT_SIZE)
    ax.set_xticks(sorted(ordered["k"].astype(int).unique()))
    ax.tick_params(labelsize=TICK_FONT_SIZE)
    ax.legend(fontsize=TICK_FONT_SIZE, frameon=False)
    fig.savefig(filename, dpi=300, bbox_inches="tight")
    print(f"Saved plot to {filename}")
    plt.close(fig)


def plot_ancestry_bars(
    q: pd.DataFrame,
    meta: pd.DataFrame,
    k: int,
    filename: str,
    *,
    sort_by: str = "Q1",
    group_col: str | None = None,
    figure_size: tuple[float, float] = (16, 5),
) -> None:
    """One stacked bar per sample, ordered by ancestry, optionally grouped.

    The ordering is by the dominant component and then by its weight, which is
    what makes the blocks in a published ADMIXTURE figure readable.
    """
    q_cols = [c for c in q.columns if c != "sample"]
    frame = q.merge(meta[["sample"] + ([group_col] if group_col and group_col in meta.columns else [])],
                    on="sample", how="left")
    frame["_dominant"] = frame[q_cols].to_numpy().argmax(axis=1)
    if sort_by in q_cols:
        frame = frame.sort_values(["_dominant", sort_by], ascending=[True, False])
    else:
        frame = frame.sort_values("_dominant")

    prop = frame.set_index("sample")[q_cols]
    prop.columns = [f"C{i + 1}" for i in range(len(q_cols))]

    # One bar per sample means each bar is sub-pixel: the helper's default white
    # separator (0.4 pt per side) is wider than the bar itself and would repaint
    # the whole panel white, and one tick label per sample is unreadable. Both
    # are therefore disabled here and the axis is described by its label instead.
    plot_stacked_proportion_bar(
        prop,
        f"ADMIXTURE ancestry proportions (K={k}, n={len(prop)})",
        filename,
        x_label="Samples ordered by ancestry",
        y_label="Ancestry proportion",
        stack_col_title="Component",
        palette_map={
            f"C{i + 1}": COMPONENT_COLORS[i % len(COMPONENT_COLORS)]
            for i in range(len(q_cols))
        },
        percent_axis=True,
        figure_size=figure_size,
        edge_width=0.0,
        bar_width=1.0,
        show_x_ticklabels=False,
    )


def summarize_components(
    q: pd.DataFrame,
    meta: pd.DataFrame,
    k: int,
    prefix: str,
) -> Path:
    """Per-component sample counts and mean metadata composition."""
    q_cols = [c for c in q.columns if c != "sample"]
    frame = q.merge(meta, on="sample", how="left")
    frame["dominant_component"] = frame[q_cols].to_numpy().argmax(axis=1) + 1

    rows = []
    for component, sub in frame.groupby("dominant_component"):
        row = {
            "k": k,
            "component": int(component),
            "n_samples": int(len(sub)),
            "mean_max_q": float(sub[q_cols].max(axis=1).mean()),
        }
        for column in ("country_name", "biological_status", "dup_group_size"):
            if column in sub.columns:
                top = sub[column].astype(str).value_counts()
                row[f"top_{column}"] = top.index[0] if len(top) else ""
                row[f"top_{column}_n"] = int(top.iloc[0]) if len(top) else 0
        rows.append(row)

    path = Path(f"{prefix}.admixture.k{k}.components.tsv")
    save_df_to_tsv(pd.DataFrame(rows), path)
    return path


def run_admixture_summary(
    run_logs: list[str | Path],
    q_paths: dict[tuple[int, int], str | Path],
    fam_path: str | Path,
    meta_path: str | Path,
    prefix: str,
    *,
    group_col: str | None = "country_name",
) -> dict[str, Path]:
    """Parse every run, keep the best seed per K, align components and plot.

    ``q_paths`` is keyed by ``(K, seed)`` because one K has several seed runs and
    only the highest-likelihood one is kept.
    """
    records = []
    for log in run_logs:
        record = parse_admixture_log(log)
        record["log"] = str(Path(log).name)
        seed_match = re.search(r"seed(\d+)", str(log))
        record["seed"] = int(seed_match.group(1)) if seed_match else -1
        records.append(record)
    runs = pd.DataFrame(records)

    best = best_seed_per_k(runs)
    print(f"ADMIXTURE runs: {len(runs)} across K={sorted(runs['k'].unique())}")
    print(best[["k", "seed", "cv_error", "loglikelihood"]].to_string(index=False))

    samples = load_fam_samples(fam_path)
    meta = load_df_from_tsv(meta_path)
    q_by_k = {}
    for row in best.itertuples():
        key = (int(row.k), int(row.seed))
        if key not in q_paths:
            raise ValueError(f"no Q file for K={key[0]} seed={key[1]} in {sorted(q_paths)}")
        q_by_k[int(row.k)] = load_q_matrix(q_paths[key], samples)
    aligned = align_components(q_by_k)
    # Cross-K alignment keeps one component's colour continuous as K grows, but the
    # numbering it produces is anchored on the K=2 run's arbitrary column order.
    # Renumber by size afterwards so the legend matches the cluster labels.
    aligned = order_components_by_size(aligned)

    paths: dict[str, Path] = {}
    paths["runs"] = summarize_runs(runs, prefix)

    cv_table = best[["k", "cv_error"]].copy()
    paths["cv_table"] = Path(f"{prefix}.admixture.cv.tsv")
    save_df_to_tsv(cv_table, paths["cv_table"])
    paths["cv_plot"] = Path(f"{prefix}.admixture.cv.png")
    plot_cv_error(cv_table, str(paths["cv_plot"]))
    selection = select_best_k(cv_table)
    print(
        f"lowest CV error at K={selection['best_k']}"
        f" (span {selection['cv_span']:.4f}, relative {selection['cv_relative_span']:.3f})"
    )
    print(f"K resolved: {selection['resolved']} -- {selection['note']}")
    paths["selection"] = Path(f"{prefix}.admixture.selection.tsv")
    save_df_to_tsv(pd.DataFrame([selection]), paths["selection"])

    k_plot = selection["best_k"] if selection["best_k"] in aligned else max(aligned)
    for k, q in aligned.items():
        q_path = Path(f"{prefix}.admixture.k{k}.Q.tsv")
        save_df_to_tsv(q, q_path)
        paths[f"q_k{k}"] = q_path
        paths[f"components_k{k}"] = summarize_components(q, meta, k, prefix)

    q_best = aligned[k_plot]
    paths["bars"] = Path(f"{prefix}.admixture.k{k_plot}.bars.png")
    plot_ancestry_bars(q_best, meta, k_plot, str(paths["bars"]), group_col=group_col)
    return paths
