"""Turn an ADMIXTURE Q matrix into sample clusters, and summarize them.

ADMIXTURE reports ancestry proportions, not clusters. Two assignments are derived
here and both are written out, because they answer different questions:

``admix_cluster``
    Hard assignment to the dominant component (argmax of Q). Always defined, so
    every sample lands somewhere; it is the right column for colouring a PCA.

``admix_cluster_confident``
    The same label when the dominant proportion reaches ``confident_threshold``,
    otherwise ``admixed``. With a shallow, highly admixed panel the median max-Q
    is well below 0.8, so a hard assignment alone would imply discrete groups
    that the data do not support. This column makes the weakly-assigned fraction
    explicit instead of hiding it.

Cluster labels are ``C1``…``CK``, assigned **by descending cluster size**: ``C1``
is always the cluster with the most samples. ADMIXTURE's own component numbering
is arbitrary and differs between runs even when the solution is identical (two
runs of the same data with identical loglikelihood can report the components in
opposite order), so sizing the labels is what makes two runs of the same cohort
comparable in a figure legend.

Note the trade-off: size-ordered labels are stable *within* one Q table but a
label no longer tracks one biological group across K. Use the component columns
(``dominant_component``) when the component identity matters.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from infra.utils.io import load_df_from_tsv, save_df_to_tsv

ADMIXED_LABEL = "admixed"


def load_q_table(path: str | Path) -> pd.DataFrame:
    """Load a ``<id>.admixture.k<K>.Q.tsv`` table (``sample`` + ``Q1``…``QK``)."""
    frame = load_df_from_tsv(path)
    if "sample" not in frame.columns:
        raise ValueError(f"{path}: no 'sample' column")
    q_cols = [c for c in frame.columns if str(c).startswith("Q")]
    if not q_cols:
        raise ValueError(f"{path}: no Q columns")
    frame[q_cols] = frame[q_cols].apply(pd.to_numeric, errors="coerce")
    return frame


def size_ordered_labels(dominant: np.ndarray) -> list[str]:
    """Component labels renumbered so ``C1`` holds the most samples.

    ``dominant`` is the zero-based dominant-component index per sample. Labels are
    ordered by descending count, with the original component index as the
    tie-break, so the result is deterministic for any Q table and does not depend
    on how ADMIXTURE happened to number its components.
    """
    counts = np.bincount(dominant, minlength=int(dominant.max()) + 1)
    order = sorted(range(len(counts)), key=lambda c: (-int(counts[c]), c))
    rank = {component: position + 1 for position, component in enumerate(order)}
    return [f"C{rank[int(d)]}" for d in dominant]


def assign_clusters(
    q: pd.DataFrame,
    *,
    confident_threshold: float = 0.7,
) -> pd.DataFrame:
    """Derive both cluster columns plus the supporting statistics."""
    q_cols = [c for c in q.columns if str(c).startswith("Q")]
    values = q[q_cols].to_numpy(dtype=float)
    if values.size == 0:
        raise ValueError("empty Q matrix")

    dominant = values.argmax(axis=1)
    max_q = values.max(axis=1)
    out = pd.DataFrame(
        {
            "sample": q["sample"].astype(str),
            "dominant_component": dominant + 1,
            "max_q": max_q,
            "admix_cluster": size_ordered_labels(dominant),
        }
    )
    out["admix_cluster_confident"] = out["admix_cluster"].where(
        out["max_q"] >= float(confident_threshold), ADMIXED_LABEL
    )
    out["confident_threshold"] = float(confident_threshold)
    return out


def summarize_clusters(
    clusters: pd.DataFrame,
    meta: pd.DataFrame | None,
    prefix: str,
    *,
    k: int,
) -> dict[str, Path]:
    """Write cluster sizes, the confident/admixed split, and metadata composition."""
    paths: dict[str, Path] = {}

    sizes = (
        clusters.groupby("admix_cluster")
        .agg(
            n_samples=("sample", "size"),
            n_confident=("admix_cluster_confident", lambda s: int((s != ADMIXED_LABEL).sum())),
            max_q_mean=("max_q", "mean"),
            max_q_median=("max_q", "median"),
            max_q_min=("max_q", "min"),
            max_q_max=("max_q", "max"),
        )
        .reset_index()
    )
    sizes.insert(0, "k", k)
    sizes["frac_confident"] = sizes["n_confident"] / sizes["n_samples"]
    paths["sizes"] = Path(f"{prefix}.clusters.k{k}.sizes.tsv")
    save_df_to_tsv(sizes, paths["sizes"])

    overall = pd.DataFrame(
        [
            {
                "k": k,
                "n_samples": len(clusters),
                "n_clusters": clusters["admix_cluster"].nunique(),
                "n_confident": int((clusters["admix_cluster_confident"] != ADMIXED_LABEL).sum()),
                "frac_confident": float(
                    (clusters["admix_cluster_confident"] != ADMIXED_LABEL).mean()
                ),
                "max_q_mean": float(clusters["max_q"].mean()),
                "max_q_median": float(clusters["max_q"].median()),
                "confident_threshold": float(clusters["confident_threshold"].iloc[0]),
            }
        ]
    )
    paths["summary"] = Path(f"{prefix}.clusters.k{k}.summary.tsv")
    save_df_to_tsv(overall, paths["summary"])

    if meta is not None and not meta.empty:
        rows = []
        merged = clusters.merge(meta, on="sample", how="left")
        for column in ("country_name", "biological_status"):
            if column not in merged.columns:
                continue
            merged[column] = merged[column].astype("object").fillna("No data")
            for cluster, sub in merged.groupby("admix_cluster"):
                top = sub[column].value_counts()
                rows.append(
                    {
                        "k": k,
                        "cluster": cluster,
                        "dimension": column,
                        "n_samples": int(len(sub)),
                        "top_level": str(top.index[0]) if len(top) else "",
                        "top_n": int(top.iloc[0]) if len(top) else 0,
                        "top_frac": float(top.iloc[0] / len(sub)) if len(top) else 0.0,
                        "n_distinct_levels": int(sub[column].nunique()),
                    }
                )
        if rows:
            paths["composition"] = Path(f"{prefix}.clusters.k{k}.composition.tsv")
            save_df_to_tsv(pd.DataFrame(rows), paths["composition"])

    print(
        f"K={k}: {len(clusters)} samples, {clusters['admix_cluster'].nunique()} clusters, "
        f"{overall.loc[0, 'frac_confident']:.1%} confident at max-Q >= "
        f"{overall.loc[0, 'confident_threshold']}"
    )
    return paths


def join_clusters_to_meta(
    meta_path: str | Path,
    clusters: pd.DataFrame,
    out_path: str | Path,
) -> Path:
    """Write the cohort metadata with the cluster columns appended."""
    meta = load_df_from_tsv(meta_path)
    if "sample" not in meta.columns:
        raise ValueError(f"{meta_path}: no 'sample' column")
    add = clusters[
        ["sample", "admix_cluster", "admix_cluster_confident", "max_q"]
    ].copy()
    merged = meta.merge(add, on="sample", how="left")
    # Samples outside the structure cohort legitimately have no cluster.
    for column in ("admix_cluster", "admix_cluster_confident"):
        merged[column] = merged[column].astype("object").fillna("not_clustered")
    out = Path(out_path)
    save_df_to_tsv(merged, out)
    print(f"wrote clustered metadata: {out} ({len(merged)} rows)")
    return out


def run_cluster_assignment(
    q_path: str | Path,
    meta_path: str | Path,
    prefix: str,
    *,
    k: int,
    confident_threshold: float = 0.7,
) -> dict[str, Path]:
    """Assign clusters, summarize them and emit the clustered metadata table."""
    q = load_q_table(q_path)
    clusters = assign_clusters(q, confident_threshold=confident_threshold)
    meta = load_df_from_tsv(meta_path)

    paths = {
        "clusters": Path(f"{prefix}.clusters.k{k}.tsv"),
    }
    save_df_to_tsv(clusters, paths["clusters"])
    paths["meta"] = join_clusters_to_meta(
        meta_path, clusters, f"{prefix}.meta.clustered.k{k}.tsv"
    )
    paths.update(summarize_clusters(clusters, meta, prefix, k=k))
    return paths
