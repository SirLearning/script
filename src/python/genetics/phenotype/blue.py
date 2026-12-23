"""Least-squares genotype means from year and replicate.

The unweighted mean treats every plot measurement equally. BLUE here is the
equal-weight marginal mean of a fixed model ``value ~ genotype + year +
replicate``: each genotype is predicted at every observed year and replicate
level, then those predictions are averaged. The result stays on the phenotype
scale, so it can be compared with the mean in the same GWAS.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import statsmodels.formula.api as smf

from infra.utils.io import load_df_generic, save_df_to_tsv, save_thresholds


def genotype_blue(plot: pd.DataFrame) -> pd.Series:
    """Return one BLUE per ``IID``, indexed by genotype id."""

    work = plot.dropna(subset=["IID", "trial_year", "rep", "value"]).copy()
    work["value"] = pd.to_numeric(work["value"], errors="coerce")
    work = work.dropna(subset=["value"])
    if work.empty:
        raise ValueError("No phenotype rows left for BLUE")
    work["IID"] = work["IID"].astype(str)
    work["trial_year"] = work["trial_year"].astype(str)
    work["rep"] = work["rep"].astype(str)

    terms = ["C(IID)"]
    if work["trial_year"].nunique() >= 2:
        terms.append("C(trial_year)")
    if work["rep"].nunique() >= 2:
        terms.append("C(rep)")
    if len(terms) == 1:
        return work.groupby("IID")["value"].mean()

    fit = smf.ols("value ~ " + " + ".join(terms), data=work).fit()
    iids = sorted(work["IID"].unique())
    years = sorted(work["trial_year"].unique())
    reps = sorted(work["rep"].unique())
    grid = pd.DataFrame(
        [(iid, year, rep) for iid in iids for year in years for rep in reps],
        columns=["IID", "trial_year", "rep"],
    )
    grid["pred"] = fit.predict(grid)
    return grid.groupby("IID")["pred"].mean()


def mean_and_blue_wide(plot_tables: list[pd.DataFrame]) -> pd.DataFrame:
    """One row per genotype, with ``{trait}_mean`` and ``{trait}_blue`` columns."""

    frames: list[pd.DataFrame] = []
    for plot in plot_tables:
        if "trait" not in plot.columns:
            raise ValueError("Plot table is missing the trait column")
        for trait_name, part in plot.groupby("trait", sort=True):
            part = part.copy()
            part["value"] = pd.to_numeric(part["value"], errors="coerce")
            blue = genotype_blue(part)
            means = part.assign(IID=part["IID"].astype(str)).groupby("IID")["value"].mean()
            frames.append(
                pd.DataFrame(
                    {
                        "IID": means.index.astype(str),
                        f"{trait_name}_mean": means.to_numpy(dtype=float),
                        f"{trait_name}_blue": [float(blue.loc[iid]) for iid in means.index.astype(str)],
                    }
                )
            )
    if not frames:
        raise ValueError("No traits found in the plot tables")
    wide = frames[0]
    for extra in frames[1:]:
        wide = wide.merge(extra, on="IID", how="outer")
    wide.insert(0, "FID", 0)
    return wide.sort_values("IID").reset_index(drop=True)


def write_mean_and_blue_pheno(
    plot_paths: list[str | Path],
    output_pheno: str | Path,
    output_thresholds: str | Path,
) -> pd.DataFrame:
    """Read replicate plot tables and write a PLINK phenotype file plus correlations."""

    tables = [load_df_generic(str(path)) for path in plot_paths]
    wide = mean_and_blue_wide(tables)
    save_df_to_tsv(wide, str(output_pheno), na_rep="NA")
    stats: dict[str, float | int] = {"n_genotypes": int(wide["IID"].nunique())}
    for column in wide.columns:
        if not column.endswith("_mean"):
            continue
        trait = column[: -len("_mean")]
        blue_col = f"{trait}_blue"
        pair = wide[[column, blue_col]].dropna()
        stats[f"n_{trait}"] = int(len(pair))
        stats[f"corr_{trait}"] = float(pair[column].corr(pair[blue_col])) if len(pair) > 2 else float("nan")
    save_thresholds(stats, str(output_thresholds))
    print(f"phenotype: {stats['n_genotypes']} genotypes, columns={list(wide.columns)}")
    return wide
