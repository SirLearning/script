"""Ask whether a named sample set is phenotypically tighter than the rest.

The comparison set is the other accessions in the same phenotype table.
Tightness is the within-group standard deviation for one trait, and the
mean pairwise Euclidean distance after z-scoring for several traits
together. Each statistic is ranked against size-matched draws from the
other accessions, so a small group is not called tight just because small
groups vary. A separate location statistic asks whether the group's mean
sits away from those same draws.

Phenotype IIDs keep a trailing ``A`` when the genotype id has one
(``P0441A``). Germplasm combine names drop that suffix (``P0441``). The
matcher tries id columns in order and keeps the first value that is a
phenotype IID.
"""

from __future__ import annotations

import re

import numpy as np
import pandas as pd

from genetics.phenotype.trial_source import normalize_genotype_id
from infra.utils.graph import (
    TWO_CATEGORY_BLUE,
    TWO_CATEGORY_RED,
    plot_bar_chart,
    plot_distribution_with_stats,
    plot_grouped_strip,
    plot_kde_density_lines,
    plot_scatter_two_categories,
)
from infra.utils.io import load_df_generic, save_df_to_tsv, save_thresholds

CLUSTER_PALETTE = ("#eb6834", "#1baf7a", "#8172b3", "#2a78d6", "#c44e52", "#937860")
PANEL_GROUP_LABEL = "panel"
UNCLUSTERED_GROUP = "unclustered"

YEAR_SUFFIX_RE = re.compile(r"((?:19|20)\d{2})$")
FOCAL_GROUP = "ck_remap"
PANEL_GROUP = "panel"
# Drawn after the panel so the smaller set stays visible.
SCATTER_PANEL = "panel"
SCATTER_FOCAL = "z_ck_remap"
MIN_GROUP_SIZE = 3


def match_remap_to_phenotype(
    remap: pd.DataFrame,
    phenotype_ids: set[str],
    id_columns: tuple[str, ...],
) -> pd.DataFrame:
    """One phenotype IID per remap row, trying ``id_columns`` in order."""

    if remap.empty:
        raise ValueError("Remap table is empty")
    missing = [col for col in id_columns if col not in remap.columns]
    if missing:
        raise ValueError(f"Remap table missing column(s) {', '.join(missing)}")

    matched: list[str] = []
    for _, row in remap.iterrows():
        phenotype_iid = ""
        for col in id_columns:
            candidate = str(row[col]).strip()
            if candidate and candidate != "nan" and candidate in phenotype_ids:
                phenotype_iid = candidate
                break
        matched.append(phenotype_iid)

    out = remap.copy()
    out["phenotype_iid"] = matched
    duplicated = [iid for iid in out["phenotype_iid"] if iid and list(out["phenotype_iid"]).count(iid) > 1]
    if duplicated:
        names = ", ".join(sorted(set(duplicated)))
        raise ValueError(f"More than one remap row matches phenotype IID(s): {names}")
    return out


def year_token(column: str) -> str:
    """Trailing trial year, so ``GW_M_g1000grn_2018`` stays ``2018``."""

    match = YEAR_SUFFIX_RE.search(str(column))
    return match.group(1) if match else str(column)


def _numeric(series: pd.Series) -> pd.Series:
    values = pd.to_numeric(series, errors="coerce")
    return values.replace([np.inf, -np.inf], np.nan)


def _finite_array(series: pd.Series) -> np.ndarray:
    values = _numeric(series).to_numpy(dtype=np.float64)
    return values[np.isfinite(values)]


def _iqr(values: np.ndarray) -> float:
    high, low = np.percentile(values, [75, 25])
    return float(high - low)


def _one_sided_low(null: np.ndarray, observed: float) -> float:
    """Fraction of the null at least as small as ``observed``, with +1 smoothing."""

    return float((1.0 + np.sum(null <= observed)) / (len(null) + 1.0))


def _two_sided_rank(null: np.ndarray, observed: float) -> float:
    p_low = _one_sided_low(null, observed)
    p_high = float((1.0 + np.sum(null >= observed)) / (len(null) + 1.0))
    return float(min(1.0, 2.0 * min(p_low, p_high)))


def compare_univariate(
    focal: np.ndarray,
    panel: np.ndarray,
    n_perm: int,
    rng: np.random.Generator,
) -> tuple[dict[str, float], np.ndarray, np.ndarray]:
    """Size-matched null for the standard deviation and the mean.

    ``panel`` is the comparison set and is not mixed back into ``focal``.
    Returns the summary, the null standard deviations, and the null means.
    """

    focal = np.asarray(focal, dtype=np.float64)
    panel = np.asarray(panel, dtype=np.float64)
    n_focal = int(focal.size)
    if n_focal < MIN_GROUP_SIZE:
        raise ValueError(f"Need at least {MIN_GROUP_SIZE} focal values, got {n_focal}")
    if int(panel.size) < n_focal:
        raise ValueError(f"Comparison panel ({panel.size}) is smaller than the focal set ({n_focal})")
    if n_perm < 1:
        raise ValueError("n_perm must be positive")

    focal_sd = float(np.std(focal, ddof=1))
    panel_sd = float(np.std(panel, ddof=1))
    null_sd = np.empty(n_perm, dtype=np.float64)
    null_mean = np.empty(n_perm, dtype=np.float64)
    for draw in range(n_perm):
        sample = rng.choice(panel, size=n_focal, replace=False)
        null_sd[draw] = np.std(sample, ddof=1)
        null_mean[draw] = float(sample.mean())

    focal_mean = float(focal.mean())
    panel_mean = float(panel.mean())
    null_median = float(np.median(null_sd))
    summary = {
        "n_focal": n_focal,
        "n_panel": int(panel.size),
        "focal_mean": focal_mean,
        "panel_mean": panel_mean,
        "focal_sd": focal_sd,
        "panel_sd": panel_sd,
        "focal_iqr": _iqr(focal),
        "panel_iqr": _iqr(panel),
        "focal_min": float(np.min(focal)),
        "focal_max": float(np.max(focal)),
        "focal_range": float(np.max(focal) - np.min(focal)),
        "panel_range": float(np.max(panel) - np.min(panel)),
        "sd_ratio_vs_panel": focal_sd / panel_sd if panel_sd > 0.0 else np.nan,
        "null_sd_median": null_median,
        "sd_ratio_vs_null_median": focal_sd / null_median if null_median > 0.0 else np.nan,
        "tighter_p": _one_sided_low(null_sd, focal_sd),
        "mean_shift_z": (focal_mean - panel_mean) / panel_sd if panel_sd > 0.0 else np.nan,
        "location_p": _two_sided_rank(null_mean, focal_mean),
    }
    return summary, null_sd, null_mean


def _mean_pairwise_distance(points: np.ndarray) -> float:
    delta = points[:, None, :] - points[None, :, :]
    distance = np.sqrt(np.sum(delta * delta, axis=2))
    upper = np.triu_indices(points.shape[0], k=1)
    return float(distance[upper].mean())


def compare_multivariate(
    focal: np.ndarray,
    panel: np.ndarray,
    n_perm: int,
    rng: np.random.Generator,
) -> tuple[dict[str, float], np.ndarray, np.ndarray]:
    """Z-score on the comparison panel, then test scatter and centroid shift.

    ``focal`` and ``panel`` are ``(n, k)`` matrices with the same columns.
    The centroid distance is the norm of the mean z-score, so it is large
    when the group sits away from the other accessions even if it is tight.
    """

    focal = np.asarray(focal, dtype=np.float64)
    panel = np.asarray(panel, dtype=np.float64)
    if focal.ndim != 2 or panel.ndim != 2 or focal.shape[1] != panel.shape[1]:
        raise ValueError("Focal and panel matrices must share the same traits")
    n_focal = int(focal.shape[0])
    if n_focal < MIN_GROUP_SIZE:
        raise ValueError(f"Need at least {MIN_GROUP_SIZE} complete focal samples, got {n_focal}")
    if int(panel.shape[0]) < n_focal:
        raise ValueError("Comparison panel is smaller than the complete focal set")

    center = panel.mean(axis=0)
    scale = panel.std(axis=0, ddof=1)
    if np.any(scale <= 0.0):
        raise ValueError("A trait has no variation in the comparison panel")
    focal_z = (focal - center) / scale
    panel_z = (panel - center) / scale

    observed_scatter = _mean_pairwise_distance(focal_z)
    observed_centroid = float(np.linalg.norm(focal_z.mean(axis=0)))
    null_scatter = np.empty(n_perm, dtype=np.float64)
    null_centroid = np.empty(n_perm, dtype=np.float64)
    for draw in range(n_perm):
        picked = rng.choice(panel_z.shape[0], size=n_focal, replace=False)
        sample = panel_z[picked]
        null_scatter[draw] = _mean_pairwise_distance(sample)
        null_centroid[draw] = float(np.linalg.norm(sample.mean(axis=0)))

    summary = {
        "n_focal": n_focal,
        "n_panel": int(panel.shape[0]),
        "n_traits": int(focal.shape[1]),
        "pairwise_distance": observed_scatter,
        "null_pairwise_median": float(np.median(null_scatter)),
        "tighter_p": _one_sided_low(null_scatter, observed_scatter),
        "centroid_distance": observed_centroid,
        "null_centroid_median": float(np.median(null_centroid)),
        "location_p": _one_sided_low(-null_centroid, -observed_centroid),
    }
    return summary, null_scatter, null_centroid


def _load_trait(spec: dict, phenotype_id_col: str) -> pd.DataFrame:
    path = spec["path"]
    frame = load_df_generic(str(path))
    if frame is None or frame.empty:
        raise ValueError(f"Empty phenotype table: {path}")
    if phenotype_id_col not in frame.columns:
        raise ValueError(f"{path} has no {phenotype_id_col} column")
    value_cols = [spec["value_col"], *spec.get("year_cols", [])]
    missing = [col for col in value_cols if col not in frame.columns]
    if missing:
        raise ValueError(f"{path} missing column(s) {', '.join(missing)}")
    keep = frame[[phenotype_id_col, *value_cols]].copy()
    keep[phenotype_id_col] = keep[phenotype_id_col].astype(str)
    if keep[phenotype_id_col].duplicated().any():
        raise ValueError(f"Duplicated {phenotype_id_col} in {path}")
    for col in value_cols:
        keep[col] = _numeric(keep[col])
    keep = keep.rename(columns={phenotype_id_col: "phenotype_iid"})
    return keep


def _null_frame(trait_id: str, statistic: str, values: np.ndarray) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "trait_id": trait_id,
            "statistic": statistic,
            "draw": np.arange(1, len(values) + 1),
            "value": values,
        }
    )


def _limits_covering(observed: float, null: np.ndarray) -> tuple[float, float]:
    low = min(float(np.min(null)), observed)
    high = max(float(np.max(null)), observed)
    pad = (high - low) * 0.06
    if pad == 0.0:
        pad = 1.0
    return low - pad, high + pad


def _plot_trait(
    trait_id: str,
    label: str,
    values: pd.DataFrame,
    summary: dict[str, float],
    null_sd: np.ndarray,
    output_prefix: str,
    focal_label: str,
) -> None:
    long = values.rename(columns={"value": "phenotype"}).dropna(subset=["phenotype"]).copy()
    n_focal = int((long["group"] == FOCAL_GROUP).sum())
    n_panel = int((long["group"] == PANEL_GROUP).sum())
    plot_kde_density_lines(
        long,
        x_col="phenotype",
        hue_col="group",
        hue_order=[PANEL_GROUP, FOCAL_GROUP],
        palette_map={PANEL_GROUP: TWO_CATEGORY_BLUE, FOCAL_GROUP: TWO_CATEGORY_RED},
        hue_labels={
            PANEL_GROUP: f"Other accessions (n={n_panel})",
            FOCAL_GROUP: f"{focal_label} (n={n_focal})",
        },
        title=f"{label}: density of accession means",
        xlabel=label,
        filename=f"{output_prefix}.{trait_id}.kde.png",
        bw_method="scott",
    )
    plot_distribution_with_stats(
        data=long,
        col="phenotype",
        title=f"{label}: CK-remap samples inside the panel",
        filename=f"{output_prefix}.{trait_id}.span.png",
        x_label=label,
        y_label="Accessions",
        bins=40,
        color=TWO_CATEGORY_BLUE,
        thresholds=[
            {
                "value": summary["focal_min"],
                "label": f"CK remap min ({summary['focal_min']:.2f})",
                "color": TWO_CATEGORY_RED,
                "linestyle": "--",
            },
            {
                "value": summary["focal_mean"],
                "label": f"CK remap mean ({summary['focal_mean']:.2f})",
                "color": TWO_CATEGORY_RED,
                "linestyle": "-",
            },
            {
                "value": summary["focal_max"],
                "label": f"CK remap max ({summary['focal_max']:.2f})",
                "color": TWO_CATEGORY_RED,
                "linestyle": ":",
            },
        ],
    )
    plot_distribution_with_stats(
        data=pd.DataFrame({"null_sd": null_sd}),
        col="null_sd",
        title=f"{label}: size-matched SD null (CK remap SD={summary['focal_sd']:.3f})",
        filename=f"{output_prefix}.{trait_id}.sd_null.png",
        x_label="Standard deviation of a size-matched draw",
        y_label="Draws",
        bins=40,
        color=TWO_CATEGORY_BLUE,
        xlim=_limits_covering(summary["focal_sd"], null_sd),
        thresholds=[
            {
                "value": summary["focal_sd"],
                "label": f"CK remap SD (tighter p={summary['tighter_p']:.4f})",
                "color": TWO_CATEGORY_RED,
                "linestyle": "-",
            }
        ],
    )


def _plot_pairs(means: pd.DataFrame, trait_order: list[tuple[str, str]], output_prefix: str) -> None:
    labels = {trait_id: label for trait_id, label in trait_order}
    plot_frame = means.copy()
    plot_frame["scatter_group"] = np.where(
        plot_frame["group"] == FOCAL_GROUP,
        SCATTER_FOCAL,
        SCATTER_PANEL,
    )
    category_labels = {
        SCATTER_PANEL: "Other accessions",
        SCATTER_FOCAL: "CK remap",
    }
    category_colors = {
        SCATTER_PANEL: "#b0b0b0",
        SCATTER_FOCAL: TWO_CATEGORY_RED,
    }
    category_sizes = {SCATTER_PANEL: 12, SCATTER_FOCAL: 42}
    category_alphas = {SCATTER_PANEL: 0.28, SCATTER_FOCAL: 0.95}
    ids = [trait_id for trait_id, _label in trait_order]
    for left, right in zip(ids, ids[1:] + ids[:1]):
        if left == right:
            continue
        pair = plot_frame.dropna(subset=[left, right])
        plot_scatter_two_categories(
            pair,
            x_col=left,
            y_col=right,
            category_col="scatter_group",
            category_labels=category_labels,
            category_colors=category_colors,
            category_sizes=category_sizes,
            category_alphas=category_alphas,
            title=f"{labels[left]} vs {labels[right]}",
            xlabel=labels[left],
            ylabel=labels[right],
            filename=f"{output_prefix}.{left}_vs_{right}.scatter.png",
            legend_below=True,
        )
        if len(ids) == 2:
            break


def _load_remap(remap_tsv: str) -> pd.DataFrame:
    remap = load_df_generic(remap_tsv)
    if remap is None or remap.empty:
        raise ValueError(f"Empty remap table: {remap_tsv}")
    return remap


def run_cohort_phenotype_consistency(
    remap_tsv: str,
    trait_specs: list[dict],
    output_prefix: str,
    *,
    focal_id_columns: tuple[str, ...] = ("dict_bam_iid", "germplasm_combine_name"),
    phenotype_id_col: str = "IID",
    focal_label: str = "CK remap",
    n_perm: int = 2000,
    seed: int = 1,
) -> dict[str, float | int | str]:
    """Write dispersion tables and plots for one remap cohort.

    ``trait_specs`` entries need ``trait_id``, ``label``, ``path`` and
    ``value_col``. Optional ``year_cols`` are tested the same way and stored
    in the dispersion table, without their own figures.

    The returned dict is the one-row threshold summary.
    """

    if not trait_specs:
        raise ValueError("trait_specs is empty")
    rng = np.random.default_rng(seed)
    loaded = [_load_trait(spec, phenotype_id_col) for spec in trait_specs]
    phenotype_ids: set[str] = set()
    for frame in loaded:
        phenotype_ids.update(frame["phenotype_iid"].tolist())

    remap = match_remap_to_phenotype(_load_remap(remap_tsv), phenotype_ids, focal_id_columns)
    focal_ids = set(remap.loc[remap["phenotype_iid"] != "", "phenotype_iid"])
    if len(focal_ids) < MIN_GROUP_SIZE:
        unmatched = remap.loc[remap["phenotype_iid"] == "", focal_id_columns[0]].astype(str).tolist()
        raise ValueError(
            f"Only {len(focal_ids)} remap rows match a phenotype IID; unmatched: {', '.join(unmatched)}"
        )

    sample = remap.copy()
    for spec, frame in zip(trait_specs, loaded):
        value_cols = [spec["value_col"], *spec.get("year_cols", [])]
        renamed = frame.rename(columns={col: f"{spec['trait_id']}::{col}" for col in value_cols})
        sample = sample.merge(renamed, on="phenotype_iid", how="left")

    dispersion_rows: list[dict] = []
    null_frames: list[pd.DataFrame] = []
    mean_columns: list[str] = []
    trait_order: list[tuple[str, str]] = []

    for spec, frame in zip(trait_specs, loaded):
        trait_id = spec["trait_id"]
        analyses = [(trait_id, spec["label"], spec["value_col"], "mean")]
        for year_col in spec.get("year_cols", []):
            year = year_token(year_col)
            analyses.append((f"{trait_id}_{year}", f"{spec['label']} {year}", year_col, "year"))

        for analysis_id, label, column, role in analyses:
            values = frame[["phenotype_iid", column]].rename(columns={column: "value"})
            values["group"] = np.where(values["phenotype_iid"].isin(focal_ids), FOCAL_GROUP, PANEL_GROUP)
            focal = _finite_array(values.loc[values["group"] == FOCAL_GROUP, "value"])
            panel = _finite_array(values.loc[values["group"] == PANEL_GROUP, "value"])
            summary, null_sd, null_mean = compare_univariate(focal, panel, n_perm, rng)
            row = {"trait_id": analysis_id, "label": label, "role": role, "source_column": column}
            row.update(summary)
            dispersion_rows.append(row)
            null_frames.append(_null_frame(analysis_id, "sd", null_sd))
            null_frames.append(_null_frame(analysis_id, "mean", null_mean))
            if role == "mean":
                mean_columns.append(trait_id)
                trait_order.append((trait_id, spec["label"]))
                _plot_trait(trait_id, spec["label"], values, summary, null_sd, output_prefix, focal_label)
                print(
                    f"{label}: focal SD {summary['focal_sd']:.4f} vs panel SD {summary['panel_sd']:.4f} "
                    f"(ratio {summary['sd_ratio_vs_panel']:.3f}); "
                    f"tighter than size-matched draws p={summary['tighter_p']:.4f}; "
                    f"mean shift {summary['mean_shift_z']:.2f} SD, location p={summary['location_p']:.4f}"
                )

    means = frame_means(loaded, trait_specs, focal_ids)
    _plot_pairs(means, trait_order, output_prefix)
    ratio_rows = [row for row in dispersion_rows if row["role"] == "mean"]
    ratio_values = [float(row["sd_ratio_vs_null_median"]) for row in ratio_rows]
    ratio_cap = max(1.25, max(ratio_values) * 1.15)
    plot_bar_chart(
        names=[row["label"] for row in ratio_rows],
        values=ratio_values,
        title="CK-remap SD relative to the median size-matched draw",
        ylabel="Focal SD / median null SD",
        filename=f"{output_prefix}.sd_ratio.bar.png",
        ylim=(0.0, ratio_cap),
        color=TWO_CATEGORY_RED,
        rotate_xlabels=15,
    )

    multi_summary, null_scatter, null_centroid = compare_multivariate(
        means.loc[means["group"] == FOCAL_GROUP, mean_columns].to_numpy(dtype=np.float64),
        means.loc[means["group"] == PANEL_GROUP, mean_columns].to_numpy(dtype=np.float64),
        n_perm,
        rng,
    )
    null_frames.append(_null_frame("multivariate", "pairwise_distance", null_scatter))
    null_frames.append(_null_frame("multivariate", "centroid_distance", null_centroid))
    print(
        "Joint traits: mean pairwise z-distance "
        f"{multi_summary['pairwise_distance']:.3f} "
        f"(tighter p={multi_summary['tighter_p']:.4f}); "
        f"centroid distance {multi_summary['centroid_distance']:.3f} "
        f"(location p={multi_summary['location_p']:.4f}); "
        f"n={multi_summary['n_focal']}"
    )
    plot_distribution_with_stats(
        data=pd.DataFrame({"pairwise_distance": null_scatter}),
        col="pairwise_distance",
        title="Joint traits: size-matched mean pairwise distance",
        filename=f"{output_prefix}.multivariate.pairwise_null.png",
        x_label="Mean pairwise distance in panel z-scores",
        y_label="Draws",
        bins=40,
        color=TWO_CATEGORY_BLUE,
        xlim=_limits_covering(multi_summary["pairwise_distance"], null_scatter),
        thresholds=[
            {
                "value": multi_summary["pairwise_distance"],
                "label": f"CK remap (tighter p={multi_summary['tighter_p']:.4f})",
                "color": TWO_CATEGORY_RED,
                "linestyle": "-",
            }
        ],
    )
    plot_distribution_with_stats(
        data=pd.DataFrame({"centroid_distance": null_centroid}),
        col="centroid_distance",
        title="Joint traits: distance of the group mean from the panel",
        filename=f"{output_prefix}.multivariate.centroid_null.png",
        x_label="Centroid distance in panel z-scores",
        y_label="Draws",
        bins=40,
        color=TWO_CATEGORY_BLUE,
        xlim=_limits_covering(multi_summary["centroid_distance"], null_centroid),
        thresholds=[
            {
                "value": multi_summary["centroid_distance"],
                "label": f"CK remap (location p={multi_summary['location_p']:.4f})",
                "color": TWO_CATEGORY_RED,
                "linestyle": "-",
            }
        ],
    )

    keep_meta = [
        col
        for col in (
            "curation_key",
            "germplasm_combine_name",
            "dict_bam_iid",
            "phenotype_iid",
            "current_germplasm_name",
            "current_germplasm_name_cn",
            "current_germplasm_accession",
            "review_decision",
        )
        if col in sample.columns
    ]
    published = sample[keep_meta].copy()
    published["group"] = np.where(published["phenotype_iid"].isin(focal_ids), FOCAL_GROUP, "unmatched")
    for trait_id, spec in zip(mean_columns, trait_specs):
        source = f"{trait_id}::{spec['value_col']}"
        published[trait_id] = sample[source] if source in sample.columns else np.nan
    # Carry the normalised combine name so P0441A and P0441 stay traceable together.
    if "germplasm_combine_name" in published.columns:
        published["combine_name_normalized"] = published["germplasm_combine_name"].map(normalize_genotype_id)

    listed_unmatched = remap.loc[remap["phenotype_iid"] == "", focal_id_columns[0]].astype(str)
    save_df_to_tsv(published, f"{output_prefix}.sample.tsv", na_rep="NA")
    save_df_to_tsv(pd.DataFrame(dispersion_rows), f"{output_prefix}.dispersion.tsv")
    save_df_to_tsv(pd.concat(null_frames, ignore_index=True), f"{output_prefix}.null.draws.tsv")

    headline: dict[str, float | int | str] = {
        "n_focal_listed": int(len(remap)),
        "n_focal_matched": int(len(focal_ids)),
        "n_focal_unmatched": int(listed_unmatched.size),
        "unmatched_ids": ",".join(listed_unmatched.tolist()) if listed_unmatched.size else "none",
        "n_perm": int(n_perm),
        "seed": int(seed),
        "multivariate_n": int(multi_summary["n_focal"]),
        "multivariate_pairwise_distance": float(multi_summary["pairwise_distance"]),
        "multivariate_tighter_p": float(multi_summary["tighter_p"]),
        "multivariate_centroid_distance": float(multi_summary["centroid_distance"]),
        "multivariate_location_p": float(multi_summary["location_p"]),
    }
    for row in ratio_rows:
        headline[f"{row['trait_id']}_sd_ratio_vs_panel"] = float(row["sd_ratio_vs_panel"])
        headline[f"{row['trait_id']}_tighter_p"] = float(row["tighter_p"])
        headline[f"{row['trait_id']}_mean_shift_z"] = float(row["mean_shift_z"])
        headline[f"{row['trait_id']}_location_p"] = float(row["location_p"])
    save_thresholds(headline, f"{output_prefix}.th.tsv")
    print(
        f"Matched {headline['n_focal_matched']} of {headline['n_focal_listed']} remap rows "
        f"({headline['unmatched_ids']}). Wrote {output_prefix}.*"
    )
    return headline


def load_group_assignment(groups_tsv: str, sample_col: str = "Sample", group_col: str = "group") -> dict[str, str]:
    """Sample -> group label from a cluster or assignment table."""
    frame = load_df_generic(groups_tsv)
    if frame is None or frame.empty:
        raise ValueError(f"Empty group table: {groups_tsv}")
    if group_col not in frame.columns:
        # The identity cluster table stores membership as one comma-joined cell.
        for candidate in ("samples", "members"):
            if candidate in frame.columns:
                mapping: dict[str, str] = {}
                for index, cell in enumerate(frame[candidate].astype(str), start=1):
                    cluster_id = frame["cluster_id"].iloc[index - 1] if "cluster_id" in frame.columns else index
                    for member in cell.split(","):
                        member = member.strip()
                        if member:
                            mapping[member] = f"cluster_{cluster_id}"
                if mapping:
                    return mapping
        raise ValueError(f"{groups_tsv} has no {group_col} column")
    return {
        str(sample): str(group)
        for sample, group in zip(frame[sample_col], frame[group_col])
        if str(group).strip()
    }


def summarize_groups(
    means: pd.DataFrame,
    group_assignment: dict[str, str],
    trait_specs: list[dict],
) -> pd.DataFrame:
    """Per-group trait mean, spread, and displacement in panel SD units."""
    trait_ids = [spec["trait_id"] for spec in trait_specs]
    labels = {spec["trait_id"]: spec["label"] for spec in trait_specs}
    rows: list[dict] = []
    for trait_id in trait_ids:
        values = pd.to_numeric(means[trait_id], errors="coerce")
        panel = values[values.notna()]
        panel_mean = float(panel.mean())
        panel_sd = float(panel.std(ddof=1))
        groups = {iid: group_assignment.get(iid, PANEL_GROUP_LABEL) for iid in means["phenotype_iid"]}
        assigned = pd.Series(
            [groups[iid] for iid in means["phenotype_iid"]], index=means.index
        )
        for group in sorted(set(assigned)):
            subset = values[assigned == group].dropna()
            if subset.empty:
                continue
            rows.append(
                {
                    "trait_id": trait_id,
                    "label": labels.get(trait_id, trait_id),
                    "group": group,
                    "n": int(subset.size),
                    "mean": float(subset.mean()),
                    "sd": float(subset.std(ddof=1)) if subset.size > 1 else np.nan,
                    "min": float(subset.min()),
                    "max": float(subset.max()),
                    "panel_mean": panel_mean,
                    "panel_sd": panel_sd,
                    "z_mean": (float(subset.mean()) - panel_mean) / panel_sd if panel_sd > 0 else np.nan,
                    "z_min": (float(subset.min()) - panel_mean) / panel_sd if panel_sd > 0 else np.nan,
                    "z_max": (float(subset.max()) - panel_mean) / panel_sd if panel_sd > 0 else np.nan,
                }
            )
    return pd.DataFrame(rows)


def run_cohort_phenotype_groups(
    remap_tsv: str,
    groups_tsv: str,
    trait_specs: list[dict],
    output_prefix: str,
    *,
    focal_id_columns: tuple[str, ...] = ("dict_bam_iid", "germplasm_combine_name"),
    phenotype_id_col: str = "IID",
    n_perm: int = 2000,
    seed: int = 1,
) -> pd.DataFrame:
    """Ask whether genetic subgroups of one cohort also separate phenotypically.

    Group membership comes from ``groups_tsv`` (a cluster table or a
    sample/group assignment). Each trait is drawn against the rest of the
    panel, and the groups are compared with each other by a permutation test
    on the mean as a last confirmation that any offset is not a fluke.
    """
    rng = np.random.default_rng(seed)
    loaded = [_load_trait(spec, phenotype_id_col) for spec in trait_specs]
    phenotype_ids: set[str] = set()
    for frame in loaded:
        phenotype_ids.update(frame["phenotype_iid"].tolist())
    remap = match_remap_to_phenotype(_load_remap(remap_tsv), phenotype_ids, focal_id_columns)
    focal_ids = {
        iid for iid in remap.loc[remap["phenotype_iid"] != "", "phenotype_iid"] if iid
    }
    assignment_all = load_group_assignment(groups_tsv)
    assignment = {iid: group for iid, group in assignment_all.items() if iid in phenotype_ids}
    # A cohort member missing from the group table is its own group, not panel:
    # folding it into the panel would hide exactly the sample being asked about.
    unclustered = sorted(focal_ids - set(assignment))
    for iid in unclustered:
        assignment[iid] = UNCLUSTERED_GROUP
    covered = focal_ids & set(assignment)
    if covered:
        missing = sorted(focal_ids - covered)
        if missing:
            print(f"Groups table does not cover {len(missing)} cohort samples: {', '.join(missing)}")

    means = frame_means(loaded, trait_specs, focal_ids)
    trait_ids = [spec["trait_id"] for spec in trait_specs]
    group_order = [PANEL_GROUP_LABEL] + sorted({assignment[i] for i in covered})
    palette = {PANEL_GROUP_LABEL: "#b0b0b0"}
    for index, group in enumerate(group_order[1:]):
        palette[group] = CLUSTER_PALETTE[index % len(CLUSTER_PALETTE)]

    summary = summarize_groups(means, assignment, trait_specs)
    summary = summary.loc[
        summary["group"].isin(group_order)
    ].reset_index(drop=True)

    labels = {spec["trait_id"]: spec["label"] for spec in trait_specs}
    for trait_id in trait_ids:
        plot_frame = means[["phenotype_iid", trait_id]].rename(columns={trait_id: "value"}).copy()
        plot_frame["group"] = [
            assignment.get(iid, PANEL_GROUP_LABEL) for iid in means["phenotype_iid"]
        ]
        plot_frame = plot_frame.loc[plot_frame["group"].isin(group_order)]
        values = plot_frame["value"].dropna()
        if values.empty:
            continue
        low, high = float(values.min()), float(values.max())
        pad = (high - low) * 0.08 or 1.0
        counts = plot_frame["group"].value_counts()
        labels_with_n = {
            group: f"{group} (n={int(counts.get(group, 0))})" for group in group_order
        }
        strip = plot_frame.copy()
        strip["group"] = strip["group"].map(labels_with_n).fillna(strip["group"])
        plot_grouped_strip(
            strip,
            value_col="value",
            group_col="group",
            group_order=[labels_with_n[group] for group in group_order if counts.get(group, 0) > 0],
            palette_map={labels_with_n[g]: palette[g] for g in group_order},
            title=f"{labels.get(trait_id, trait_id)}: cohort subgroups against the panel",
            filename=f"{output_prefix}.groups.{trait_id}.strip.png",
            xlabel="Group",
            ylabel=labels.get(trait_id, trait_id),
            background_col=labels_with_n[PANEL_GROUP_LABEL],
            ylim=(low - pad, high + pad),
        )

    # One normalised view: every trait in panel SD units, coloured by group.
    z_rows: list[dict] = []
    for trait_id in trait_ids:
        values = pd.to_numeric(means[trait_id], errors="coerce")
        panel_mean = float(values.mean())
        panel_sd = float(values.std(ddof=1))
        if panel_sd <= 0:
            continue
        groups = [assignment.get(iid, PANEL_GROUP_LABEL) for iid in means["phenotype_iid"]]
        for z, group, iid in zip((values - panel_mean) / panel_sd, groups, means["phenotype_iid"]):
            if pd.isna(z) or group not in group_order:
                continue
            z_rows.append(
                {"phenotype_iid": iid, "trait": labels.get(trait_id, trait_id), "z": float(z), "group": group}
            )
    if z_rows:
        z_frame = pd.DataFrame(z_rows)
        plot_grouped_strip(
            z_frame,
            value_col="z",
            group_col="trait",
            group_order=[labels[t] for t in trait_ids],
            hue_col="group",
            hue_order=group_order,
            hue_labels={g: g for g in group_order},
            palette_map=palette,
            title="Cohort subgroups in panel SD units (0 = panel mean)",
            filename=f"{output_prefix}.groups.zscore_strip.png",
            xlabel="Trait",
            ylabel="Panel SD units",
            ylim=(-4.0, 2.0),
            point_size=30,
            background_point_size=7,
            figure_size=(10, 6.5),
        )

    save_df_to_tsv(summary, f"{output_prefix}.groups.summary.tsv")
    detail = means.copy()
    detail["group"] = [assignment.get(iid, PANEL_GROUP_LABEL) for iid in means["phenotype_iid"]]
    tracked = [column for column in ("germplasm_combine_name", "dict_bam_iid", "current_germplasm_name", "current_germplasm_name_cn") if column in remap.columns]
    if tracked:
        detail = detail.merge(
            remap.loc[:, ["phenotype_iid", *tracked]].drop_duplicates("phenotype_iid"),
            on="phenotype_iid",
            how="left",
        )
    save_df_to_tsv(detail.loc[detail["group"] != PANEL_GROUP_LABEL], f"{output_prefix}.groups.samples.tsv")

    headline: dict[str, object] = {
        "n_groups": int(len(group_order) - 1),
        "groups": ",".join(group_order[1:]),
        "n_cohort_samples": int(len(covered)),
    }
    for trait_id in trait_ids:
        subset = summary.loc[(summary["trait_id"] == trait_id) & (summary["group"] != PANEL_GROUP_LABEL)]
        if subset.empty:
            continue
        headline[f"{trait_id}_group_z_spread"] = float(subset["z_mean"].max() - subset["z_mean"].min())
        for row in subset.itertuples(index=False):
            headline[f"{trait_id}_{row.group}_z_mean"] = float(row.z_mean)
        # Permutation test: are the group means more separated than a random split?
        observed = float(subset["mean"].max() - subset["mean"].min())
        cohort_groups = [
            assignment.get(iid, PANEL_GROUP_LABEL) for iid in means["phenotype_iid"]
        ]
        sizes = [
            int(
                np.sum(
                    (np.asarray(cohort_groups) == group)
                    & means[trait_id].notna().to_numpy()
                )
            )
            for group in group_order[1:]
        ]
        pool = means.loc[means["phenotype_iid"].isin(covered), trait_id].dropna().to_numpy(dtype=float)
        null_gap = np.empty(n_perm)
        if pool.size >= sum(sizes) and sum(sizes) > 0:
            for draw in range(n_perm):
                shuffled = rng.permutation(pool)
                chunks, start = [], 0
                for size in sizes:
                    chunks.append(shuffled[start : start + size])
                    start += size
                null_gap[draw] = max(float(np.mean(chunk)) for chunk in chunks if chunk.size) - min(
                    float(np.mean(chunk)) for chunk in chunks if chunk.size
                )
            headline[f"{trait_id}_group_mean_gap"] = observed
            headline[f"{trait_id}_group_split_p"] = float(
                (1.0 + np.sum(null_gap >= observed)) / (n_perm + 1.0)
            )
    save_thresholds(headline, f"{output_prefix}.groups.th.tsv")
    print(f"Wrote {output_prefix}.groups.* for {len(group_order) - 1} group(s): {', '.join(group_order[1:])}")
    return summary


def frame_means(loaded: list[pd.DataFrame], trait_specs: list[dict], focal_ids: set[str]) -> pd.DataFrame:
    """Accessions that have a finite mean on every requested trait."""

    merged = loaded[0][["phenotype_iid", trait_specs[0]["value_col"]]].rename(
        columns={trait_specs[0]["value_col"]: trait_specs[0]["trait_id"]}
    )
    for spec, frame in zip(trait_specs[1:], loaded[1:]):
        piece = frame[["phenotype_iid", spec["value_col"]]].rename(columns={spec["value_col"]: spec["trait_id"]})
        merged = merged.merge(piece, on="phenotype_iid", how="outer")
    trait_ids = [spec["trait_id"] for spec in trait_specs]
    complete = merged.dropna(subset=trait_ids).copy()
    complete["group"] = np.where(complete["phenotype_iid"].isin(focal_ids), FOCAL_GROUP, PANEL_GROUP)
    return complete
