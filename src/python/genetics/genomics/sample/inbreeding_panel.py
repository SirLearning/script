"""Inbreeding on one common-site panel: pooled F, chromosome median, and LOCO.

PLINK2 ``--het`` on the whole panel estimates one F per sample. A few
excess-heterozygosity regions pull that F down and raise the residual
heterozygosity ``1-F`` that later sets the theoretical het rate. Two estimates
from the same panel are reported beside it:

* ``F_chr_median``: median of per-chromosome ``--het`` F. A chromosome is used
  only when its median observed-site count is at least ``min_obs``.
* ``F_loco_median``: median of leave-one-chromosome-out ``--het`` F, with the
  same site-count rule on the held-in set.

``(1-F_alt)/(1-F_panel)`` is the relative change in residual heterozygosity.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from infra.utils.graph import plot_faceted_histograms, plot_scatter_with_thresholds
from infra.utils.io import save_df_to_tsv, save_thresholds

SUBGENOME_ORDER = ("A", "B", "D", "Others")
SUBGENOME_COLORS = {
    "A": "#4c78a8",
    "B": "#f58518",
    "D": "#54a24b",
    "Others": "#b279a2",
}


def f_from_hom_counts(observed_hom, expected_hom, observed_n):
    """PLINK2 inbreeding ``(O(HOM)-E(HOM)) / (OBS_CT-E(HOM))``."""
    observed_hom = np.asarray(observed_hom, dtype=float)
    expected_hom = np.asarray(expected_hom, dtype=float)
    observed_n = np.asarray(observed_n, dtype=float)
    denom = observed_n - expected_hom
    with np.errstate(divide="ignore", invalid="ignore"):
        value = (observed_hom - expected_hom) / denom
    return np.where(np.isfinite(denom) & (denom > 0), value, np.nan)


def _as_het_frame(df: pd.DataFrame) -> pd.DataFrame:
    work = df.copy()
    work.columns = [str(c).replace("#", "") for c in work.columns]
    if "Sample" not in work.columns:
        if "IID" in work.columns:
            work = work.rename(columns={"IID": "Sample"})
        else:
            raise ValueError(f"het table has no sample column: {list(work.columns)}")
    rename = {"O(HOM)": "O_HOM", "E(HOM)": "E_HOM"}
    work = work.rename(columns=rename)
    for col in ("O_HOM", "E_HOM", "OBS_CT", "F"):
        if col not in work.columns:
            raise ValueError(f"het table missing {col}")
        work[col] = pd.to_numeric(work[col], errors="coerce")
    return work[["Sample", "O_HOM", "E_HOM", "OBS_CT", "F"]].copy()


def load_het_table(path: str) -> pd.DataFrame:
    """Read a plink2 ``--het`` table. The published files are tab-separated;
    a raw plink2 file is whitespace-separated."""
    header = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    if not header:
        raise ValueError(f"empty het table: {path}")
    sep = "\t" if "\t" in header[0] else r"\s+"
    loaded = pd.read_csv(path, sep=sep)
    if loaded.empty:
        raise ValueError(f"empty het table: {path}")
    return _as_het_frame(loaded)


def _parse_tagged_het_name(path: Path) -> tuple[str, str, str]:
    """``A.13.chr.het`` / ``Others.0.loco.het`` -> subgenome, chromosome, kind."""
    parts = path.name.split(".")
    if len(parts) < 4 or parts[-1] != "het":
        raise ValueError(f"expected <subgenome>.<chr>.<chr|loco>.het, got {path.name}")
    return parts[0], parts[1], parts[2]


def _parse_panel_name(path: Path) -> str:
    """``A.info.het`` -> ``A``."""
    name = path.name
    if not name.endswith(".info.het"):
        raise ValueError(f"expected <subgenome>.info.het, got {name}")
    return name[: -len(".info.het")]


def chromosome_is_usable(frame: pd.DataFrame, min_obs: float) -> bool:
    obs = pd.to_numeric(frame["OBS_CT"], errors="coerce")
    median_obs = float(np.nanmedian(obs.to_numpy()))
    return bool(np.isfinite(median_obs) and median_obs >= float(min_obs))


def _median_f_by_sample(frames: list[pd.DataFrame]) -> pd.Series:
    if not frames:
        return pd.Series(dtype=float)
    stacked = pd.concat(
        [frame.set_index("Sample")["F"] for frame in frames],
        axis=1,
    )
    return stacked.median(axis=1, skipna=True)


def summarize_inbreeding(
    panel_by_sg: dict[str, pd.DataFrame],
    chr_frames: dict[tuple[str, str], pd.DataFrame],
    loco_frames: dict[tuple[str, str], pd.DataFrame],
    min_obs: float = 100,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per-sample panel / chromosome-median / LOCO F, plus a chromosome table."""
    chr_rows = []
    usable: dict[tuple[str, str], pd.DataFrame] = {}
    for key, frame in chr_frames.items():
        sg, chrom = key
        keep = chromosome_is_usable(frame, min_obs)
        if keep:
            usable[key] = frame
        obs = pd.to_numeric(frame["OBS_CT"], errors="coerce")
        f_vals = pd.to_numeric(frame["F"], errors="coerce")
        chr_rows.append(
            {
                "subgenome": sg,
                "chromosome": chrom,
                "median_obs": float(np.nanmedian(obs.to_numpy())),
                "median_F": float(np.nanmedian(f_vals.to_numpy())),
                "median_one_minus_F": float(np.nanmedian(1.0 - f_vals.to_numpy())),
                "n_samples": int(frame["Sample"].nunique()),
                "usable": bool(keep),
            }
        )
    chr_table = pd.DataFrame(chr_rows)
    if not chr_table.empty:
        chr_table["_chrom_num"] = pd.to_numeric(chr_table["chromosome"], errors="coerce")
        chr_table = chr_table.sort_values(["subgenome", "_chrom_num"]).drop(columns="_chrom_num")

    loco_usable = {
        key: frame
        for key, frame in loco_frames.items()
        if chromosome_is_usable(frame, min_obs)
    }

    sample_rows = []
    for sg, panel in panel_by_sg.items():
        base = panel.copy()
        base["F_panel"] = base["F"]
        base["one_minus_F_panel"] = 1.0 - base["F_panel"]
        chr_list = [frame for (sub, _chrom), frame in usable.items() if sub == sg]
        loco_list = [frame for (sub, _chrom), frame in loco_usable.items() if sub == sg]
        f_chr = _median_f_by_sample(chr_list)
        f_loco = _median_f_by_sample(loco_list)
        base = base.merge(
            f_chr.rename("F_chr_median"),
            left_on="Sample",
            right_index=True,
            how="left",
        )
        base = base.merge(
            f_loco.rename("F_loco_median"),
            left_on="Sample",
            right_index=True,
            how="left",
        )
        base["one_minus_F_chr_median"] = 1.0 - base["F_chr_median"]
        base["one_minus_F_loco"] = 1.0 - base["F_loco_median"]
        denom = base["one_minus_F_panel"].where(base["one_minus_F_panel"] > 1e-6)
        base["residual_ratio_chr"] = base["one_minus_F_chr_median"] / denom
        base["residual_ratio_loco"] = base["one_minus_F_loco"] / denom
        base["subgenome"] = sg
        base["n_chr"] = len(chr_list)
        base["n_loco"] = len(loco_list)
        sample_rows.append(base)
    if not sample_rows:
        return pd.DataFrame(), chr_table
    samples = pd.concat(sample_rows, ignore_index=True)
    keep_cols = [
        "subgenome",
        "Sample",
        "F_panel",
        "one_minus_F_panel",
        "F_chr_median",
        "one_minus_F_chr_median",
        "residual_ratio_chr",
        "F_loco_median",
        "one_minus_F_loco",
        "residual_ratio_loco",
        "n_chr",
        "n_loco",
        "OBS_CT",
    ]
    return samples[keep_cols], chr_table


def _facet_order(samples: pd.DataFrame) -> list[str]:
    present = set(samples["subgenome"].astype(str))
    return [sg for sg in SUBGENOME_ORDER if sg in present]


def _shared_limits(left: pd.Series, right: pd.Series) -> tuple[float, float]:
    vals = pd.concat([left, right], ignore_index=True)
    vals = pd.to_numeric(vals, errors="coerce").replace([np.inf, -np.inf], np.nan).dropna()
    if vals.empty:
        return 0.0, 1.0
    lo = float(vals.min())
    hi = float(vals.max())
    pad = max(0.005, 0.05 * (hi - lo if hi > lo else 0.01))
    return lo - pad, hi + pad


def ana_inbreeding_panel(
    panel_hets: list[str],
    chr_hets: list[str],
    loco_hets: list[str],
    output_prefix: str,
    min_obs: float = 100,
    panel_note: str | None = None,
) -> None:
    """Write sample and chromosome inbreeding tables and the comparison figures.

    ``panel_note`` names the site set when it is not the full panel, for example
    sites kept by the excess-het filter.
    """
    panel_by_sg = {_parse_panel_name(Path(path)): load_het_table(path) for path in panel_hets}
    chr_frames = {}
    for path in chr_hets:
        sg, chrom, kind = _parse_tagged_het_name(Path(path))
        if kind != "chr":
            raise ValueError(f"chromosome het file has kind {kind}: {path}")
        chr_frames[(sg, chrom)] = load_het_table(path)
    loco_frames = {}
    for path in loco_hets:
        sg, chrom, kind = _parse_tagged_het_name(Path(path))
        if kind != "loco":
            raise ValueError(f"LOCO het file has kind {kind}: {path}")
        loco_frames[(sg, chrom)] = load_het_table(path)

    samples, chromosomes = summarize_inbreeding(
        panel_by_sg, chr_frames, loco_frames, min_obs=min_obs
    )
    save_df_to_tsv(samples, f"{output_prefix}.sample.f_compare.info.tsv", float_format="%.6f")
    save_df_to_tsv(chromosomes, f"{output_prefix}.chromosome.f.info.tsv", float_format="%.6f")

    order = _facet_order(samples)
    colors = {sg: SUBGENOME_COLORS[sg] for sg in order}
    summary = {"min_obs": float(min_obs), "n_samples": int(len(samples))}
    for sg in order:
        part = samples[samples["subgenome"] == sg]
        summary[f"{sg}_median_F_panel"] = float(part["F_panel"].median())
        summary[f"{sg}_median_one_minus_F_panel"] = float(part["one_minus_F_panel"].median())
        summary[f"{sg}_median_residual_ratio_chr"] = float(part["residual_ratio_chr"].median())
        summary[f"{sg}_median_residual_ratio_loco"] = float(part["residual_ratio_loco"].median())
    if panel_note:
        summary["panel_note"] = panel_note
    save_thresholds(summary, f"{output_prefix}.f_compare.th.tsv")
    print(summary)

    f_title = "Sample inbreeding on the test_v2 common panel"
    f_xlabel = "Inbreeding coefficient F (all sites in the panel)"
    residual_title = "Residual heterozygosity 1-F on the test_v2 common panel"
    pooled_xlabel = "F from all sites in the panel"
    if panel_note:
        f_title = f"{f_title}\n{panel_note}"
        f_xlabel = f"Inbreeding coefficient F ({panel_note})"
        residual_title = f"{residual_title}\n{panel_note}"
        pooled_xlabel = f"F from {panel_note}"

    plot_faceted_histograms(
        samples,
        x_col="F_panel",
        facet_col="subgenome",
        facet_order=order,
        facet_colors=colors,
        title=f_title,
        filename=f"{output_prefix}.f_panel.dist.png",
        xlabel=f_xlabel,
        ylabel="Samples",
        bins=40,
    )
    plot_faceted_histograms(
        samples,
        x_col="one_minus_F_panel",
        facet_col="subgenome",
        facet_order=order,
        facet_colors=colors,
        title=residual_title,
        filename=f"{output_prefix}.one_minus_f.dist.png",
        xlabel="1 - F",
        ylabel="Samples",
        bins=40,
    )
    ratio_line = [{"value": 1.0, "label": "No change", "color": "#333333", "linestyle": "--"}]
    plot_faceted_histograms(
        samples,
        x_col="residual_ratio_chr",
        facet_col="subgenome",
        facet_order=order,
        facet_colors=colors,
        title="Chromosome-median residual heterozygosity relative to the pooled estimate",
        filename=f"{output_prefix}.residual_ratio_chr.dist.png",
        xlabel="(1 - F_chromosome_median) / (1 - F_panel)",
        ylabel="Samples",
        bins=40,
        thresholds=ratio_line,
    )
    plot_faceted_histograms(
        samples,
        x_col="residual_ratio_loco",
        facet_col="subgenome",
        facet_order=order,
        facet_colors=colors,
        title="Leave-one-chromosome-out residual heterozygosity relative to the pooled estimate",
        filename=f"{output_prefix}.residual_ratio_loco.dist.png",
        xlabel="(1 - F_LOCO_median) / (1 - F_panel)",
        ylabel="Samples",
        bins=40,
        thresholds=ratio_line,
    )

    usable_chr = chromosomes[chromosomes["usable"]].copy() if not chromosomes.empty else chromosomes
    if not usable_chr.empty:
        usable_chr["chromosome_num"] = pd.to_numeric(usable_chr["chromosome"], errors="coerce")
        plot_scatter_with_thresholds(
            usable_chr,
            x_col="chromosome_num",
            y_col="median_F",
            group_col="subgenome",
            hue_order=order,
            hue_palette=colors,
            title="Median sample F by chromosome (chromosomes with enough sites)",
            filename=f"{output_prefix}.chromosome_median_f.png",
            xlabel="Chromosome",
            ylabel="Median sample F",
        )

    x_lim = _shared_limits(samples["F_panel"], samples["F_chr_median"])
    plot_scatter_with_thresholds(
        samples,
        x_col="F_panel",
        y_col="F_chr_median",
        group_col="subgenome",
        hue_order=order,
        hue_palette=colors,
        identity_line=True,
        title="Pooled F versus the median of per-chromosome F",
        filename=f"{output_prefix}.f_panel_vs_chr_median.png",
        xlabel=pooled_xlabel,
        ylabel="Median of per-chromosome F",
        xlim=x_lim,
        ylim=x_lim,
        s=12,
        alpha=0.35,
    )
    loco_lim = _shared_limits(samples["F_panel"], samples["F_loco_median"])
    plot_scatter_with_thresholds(
        samples,
        x_col="F_panel",
        y_col="F_loco_median",
        group_col="subgenome",
        hue_order=order,
        hue_palette=colors,
        identity_line=True,
        title="Pooled F versus the median leave-one-chromosome-out F",
        filename=f"{output_prefix}.f_panel_vs_loco.png",
        xlabel=pooled_xlabel,
        ylabel="Median leave-one-chromosome-out F",
        xlim=loco_lim,
        ylim=loco_lim,
        s=12,
        alpha=0.35,
    )
