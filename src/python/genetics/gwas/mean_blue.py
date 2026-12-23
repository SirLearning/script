"""Compare association results from a mean phenotype and its BLUE.

Reads the published single-variant tables (plink2 ``*.glm.linear`` and GCTA
``*.fastGWA``) and gene-burden tables (``*.burden.tsv``). For each pair it
reports lambda, genome-wide hit overlap, and the rank correlation of -log10 P.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, spearmanr

from infra.utils.graph import plot_scatter_with_thresholds
from infra.utils.io import load_df_generic, save_df_to_tsv

GENOMEWIDE_P = 5e-8
NULL_MEDIAN_CHISQ = float(chi2.ppf(0.5, 1))


def _p_table(path: str | Path) -> pd.DataFrame:
    frame = load_df_generic(str(path))
    if frame is None or frame.empty:
        raise ValueError(f"Empty association table: {path}")
    frame.columns = [str(column).lstrip("#") for column in frame.columns]
    id_col = next((name for name in ("ID", "SNP", "gene") if name in frame.columns), None)
    p_col = next((name for name in ("P", "p_value", "PVALUE") if name in frame.columns), None)
    if id_col is None or p_col is None:
        raise ValueError(f"No ID/P columns in {path}: {list(frame.columns)}")
    work = frame
    if "TEST" in work.columns:
        work = work[work["TEST"].astype(str) == "ADD"]
    out = pd.DataFrame(
        {
            "ID": work[id_col].astype(str),
            "P": pd.to_numeric(work[p_col], errors="coerce"),
        }
    )
    if "BETA" in work.columns:
        out["BETA"] = pd.to_numeric(work["BETA"], errors="coerce")
    elif "beta" in work.columns:
        out["BETA"] = pd.to_numeric(work["beta"], errors="coerce")
    return out.dropna(subset=["P"]).drop_duplicates("ID", keep="first")


def _lambda_gc(p_values: pd.Series) -> float:
    finite = p_values[(p_values > 0) & (p_values <= 1)]
    if finite.empty:
        return float("nan")
    observed = chi2.ppf(1.0 - finite.to_numpy(dtype=float), 1)
    return float(np.median(observed) / NULL_MEDIAN_CHISQ)


def compare_p_tables(mean_path: str | Path, blue_path: str | Path) -> dict[str, float | int | str]:
    """Summarise one mean-versus-BLUE pair of association tables."""

    mean_df = _p_table(mean_path)
    blue_df = _p_table(blue_path)
    merged = mean_df.merge(blue_df, on="ID", suffixes=("_mean", "_blue"))
    mean_hit = set(mean_df.loc[mean_df["P"] < GENOMEWIDE_P, "ID"])
    blue_hit = set(blue_df.loc[blue_df["P"] < GENOMEWIDE_P, "ID"])
    both = mean_hit & blue_hit
    spearman = float("nan")
    if len(merged) >= 3:
        log_mean = -np.log10(merged["P_mean"].clip(lower=1e-300))
        log_blue = -np.log10(merged["P_blue"].clip(lower=1e-300))
        result = spearmanr(log_mean, log_blue)
        spearman = float(getattr(result, "statistic", result.correlation))
    mean_top = mean_df.loc[mean_df["P"].idxmin()]
    blue_top = blue_df.loc[blue_df["P"].idxmin()]
    return {
        "n_mean": int(len(mean_df)),
        "n_blue": int(len(blue_df)),
        "n_shared": int(len(merged)),
        "lambda_mean": _lambda_gc(mean_df["P"]),
        "lambda_blue": _lambda_gc(blue_df["P"]),
        "n_hit_mean": int(len(mean_hit)),
        "n_hit_blue": int(len(blue_hit)),
        "n_hit_shared": int(len(both)),
        "spearman_logp": spearman,
        "top_mean": str(mean_top["ID"]),
        "p_top_mean": float(mean_top["P"]),
        "top_blue": str(blue_top["ID"]),
        "p_top_blue": float(blue_top["P"]),
        "same_top": int(str(mean_top["ID"]) == str(blue_top["ID"])),
    }


def _scatter(mean_path: Path, blue_path: Path, filename: Path, title: str) -> None:
    merged = _p_table(mean_path).merge(_p_table(blue_path), on="ID", suffixes=("_mean", "_blue"))
    if merged.empty:
        return
    merged["logp_mean"] = -np.log10(merged["P_mean"].clip(lower=1e-300))
    merged["logp_blue"] = -np.log10(merged["P_blue"].clip(lower=1e-300))
    plot_scatter_with_thresholds(
        merged,
        "logp_mean",
        "logp_blue",
        title,
        str(filename),
        xlabel="-log10 P (mean)",
        ylabel="-log10 P (BLUE)",
        alpha=0.35,
        s=8,
    )


def run_mean_blue_compare(
    common_assoc_dir: str | Path,
    exon_assoc_dir: str | Path,
    output_prefix: str | Path,
    *,
    traits: tuple[tuple[str, str], ...] = (
        ("PH_M_cm_mean", "PH_M_cm_blue"),
        ("DTH_mean", "DTH_blue"),
    ),
    subgenomes: tuple[str, ...] = ("A", "B", "D", "Others"),
    burden_sets: tuple[str, ...] = (
        "plof_any",
        "plof_rare_wap_le",
        "protein_altering_any",
        "protein_altering_rare_wap_le",
    ),
) -> pd.DataFrame:
    """Write one summary row per available mean/BLUE association pair."""

    common_dir = Path(common_assoc_dir)
    exon_dir = Path(exon_assoc_dir)
    prefix = Path(output_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    rows: list[dict] = []

    def _add(kind: str, subgenome: str, label: str, mean_file: Path, blue_file: Path) -> None:
        if not mean_file.exists() or not blue_file.exists():
            print(f"missing {kind} {subgenome} {label}: {mean_file.name} / {blue_file.name}")
            return
        stats = compare_p_tables(mean_file, blue_file)
        stats.update({"kind": kind, "subgenome": subgenome, "contrast": label})
        rows.append(stats)
        _scatter(
            mean_file,
            blue_file,
            prefix.parent / f"{prefix.name}.{kind}.{subgenome}.{label}.png",
            f"{kind} {subgenome} {label}: mean vs BLUE",
        )

    for mean_trait, blue_trait in traits:
        label = mean_trait.replace("_mean", "")
        for subgenome in subgenomes:
            _add(
                "glm",
                subgenome,
                label,
                common_dir / f"{subgenome}.{mean_trait}.glm.linear",
                common_dir / f"{subgenome}.{blue_trait}.glm.linear",
            )
            _add(
                "gcta",
                subgenome,
                label,
                common_dir / f"{subgenome}.{mean_trait}.gcta.fastGWA",
                common_dir / f"{subgenome}.{blue_trait}.gcta.fastGWA",
            )
            if subgenome == "Others":
                continue
            for set_name in burden_sets:
                _add(
                    "burden",
                    subgenome,
                    f"{label}.{set_name}",
                    exon_dir / f"{subgenome}.{mean_trait}.{set_name}.burden.tsv",
                    exon_dir / f"{subgenome}.{blue_trait}.{set_name}.burden.tsv",
                )

    if not rows:
        raise ValueError(f"No mean/BLUE association pairs under {common_dir} and {exon_dir}")
    summary = pd.DataFrame(rows)
    save_df_to_tsv(summary, f"{prefix}.tsv")
    print(f"mean vs BLUE: {len(summary)} comparisons -> {prefix}.tsv")
    return summary
