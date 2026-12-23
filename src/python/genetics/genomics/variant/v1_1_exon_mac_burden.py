"""WAP v1_1_exon coding-mask MAC filters and burden genotype changes.

The analysis uses the 1,993 WAP common samples already packed in the
``analysis_input/{A,B,D}.analysis.{bed,bim,fam}`` matrices.  Coding masks are
joined to the BED row order through ``{A,B,D}.variant_sets.tsv``.  For every
threshold MAC >= 3, 5, ..., 100 the script records:

* LoF and non-LoF protein-altering site counts by subgenome;
* the per-gene x per-sample unweighted minor-allele COUNT and carrier states
  before and after each MAC filter, and their change from the unfiltered
  baseline.

Only PNG plots are written; no PDF is created by this module.
"""

from __future__ import annotations

import glob
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from infra.utils.graph import (
    LEGEND_FONT_SIZE,
    SUBGENOME_COLORS,
    TICK_FONT_SIZE,
    TITLE_FONT_SIZE,
    X_LABEL_FONT_SIZE,
    Y_LABEL_FONT_SIZE,
    save_figure,
)
from infra.utils.io import save_df_to_tsv

OUTPUT_PREFIX = "v1_1_exon_mac_burden"
THRESHOLDS = tuple(range(3, 101))
BASELINE_THRESHOLD = 0
GROUPS = ("LoF", "Protein_altering")
GROUP_LABEL = {
    "LoF": "LoF",
    "Protein_altering": "Protein-altering (non-LoF)",
}
GROUP_MASKS = {
    "LoF": {"plof_high"},
    "Protein_altering": {"protein_altering", "mis_consensus", "mis_severe"},
}
INVALID_GENES = frozenset({"", "-", "NA", "."})
BED_CHUNK_ROWS = 2048
BASE_COLUMNS = [
    "arm",
    "group",
    "threshold",
    "threshold_label",
    "n_samples",
    "n_genes",
    "n_variants_all",
    "n_variants_gene",
    "n_sites_no_gene",
    "carrier_cells_baseline",
    "carrier_cells_threshold",
    "carrier_cells_lost",
    "carrier_cells_lost_fraction",
    "total_dosage_baseline",
    "total_dosage_threshold",
    "total_dosage_lost",
    "total_dosage_lost_fraction",
    "changed_count_cells",
]
HIST_COLUMNS = ["arm", "group", "mac", "n_sites_all", "n_sites_gene"]


def _read_keep_ids(path: str | Path) -> list[str]:
    ids: list[str] = []
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            text = line.strip()
            if text and not text.startswith("#"):
                ids.append(text)
    return ids


def _read_fam_ids(path: str | Path) -> list[str]:
    fam = pd.read_csv(
        path,
        sep=r"\s+",
        header=None,
        names=["fid", "iid", "pat", "mat", "sex", "pheno"],
        usecols=["iid"],
        dtype=str,
    )
    return fam["iid"].astype(str).tolist()


def _overview_bins() -> list[tuple[int, int, str]]:
    return [
        (0, 0, "0"),
        (1, 2, "1-2"),
        (3, 5, "3-5"),
        (6, 10, "6-10"),
        (11, 20, "11-20"),
        (21, 50, "21-50"),
        (51, 100, "51-100"),
        (101, 200, "101-200"),
        (201, 500, "201-500"),
        (501, 1000, "501-1000"),
        (1001, 1993, "1001-1993"),
    ]


def _decode_packed_rows(
    packed: np.ndarray, n_samples: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Decode PLINK BED 2-bit rows into ALT counts, MAC and minor dosage.

    ``A1`` equals ALT for the v1_1_exon analysis BED files (verified by their
    bed audit).  Missing calls are code 1: they are excluded from allele
    counts and from the dosage sum.  The returned dosage is the dosage of the
    minor allele, so it can be summed across variants without any further
    orientation correction.
    """
    m, n_bytes = packed.shape
    codes = np.empty((m, n_bytes, 4), dtype=np.uint8)
    codes[:, :, 0] = packed & 3
    codes[:, :, 1] = (packed >> 2) & 3
    codes[:, :, 2] = (packed >> 4) & 3
    codes[:, :, 3] = (packed >> 6) & 3
    flat = codes.reshape(m, n_bytes * 4)[:, :n_samples]

    n0 = np.count_nonzero(flat == 0, axis=1)
    n2 = np.count_nonzero(flat == 2, axis=1)
    n3 = np.count_nonzero(flat == 3, axis=1)
    called = n0 + n2 + n3
    an = 2 * called
    alt = 2 * n0 + n2
    ref = an - alt
    mac = np.minimum(alt, ref)

    alt_dosage = np.array([2, 0, 1, 0], dtype=np.int8)[flat]
    flip = alt > ref
    minor = np.where(flip[:, None], 2 - alt_dosage, alt_dosage)
    missing = flat == 1
    minor[missing] = 0
    return alt.astype(np.int32), called.astype(np.int32), mac.astype(np.int32), minor


def _add_gene_sums(
    matrix: np.ndarray, gene_ids: np.ndarray, dosage: np.ndarray, sign: int
) -> None:
    if gene_ids.size == 0:
        return
    order = np.argsort(gene_ids, kind="stable")
    ordered_genes = gene_ids[order]
    ordered_dosage = dosage[order].astype(np.int32, copy=False)
    unique_genes, starts = np.unique(ordered_genes, return_index=True)
    sums = np.add.reduceat(ordered_dosage, starts, axis=0)
    if sign > 0:
        matrix[unique_genes] += sums
    else:
        matrix[unique_genes] -= sums


def build_catalog(
    *,
    arm: str,
    bed_path: str | Path,
    bim_path: str | Path,
    fam_path: str | Path,
    keep_path: str | Path,
    audit_path: str | Path,
    variant_sets_path: str | Path,
) -> dict:
    """Load BED order, variant masks/genes, and validate the WAP sample set."""
    keep_ids = _read_keep_ids(keep_path)
    samples = _read_fam_ids(fam_path)
    if len(keep_ids) != len(set(keep_ids)):
        raise ValueError(f"{arm}: keep list contains duplicate sample IDs")
    if len(samples) != len(set(samples)) or set(samples) != set(keep_ids):
        raise ValueError(f"{arm}: BED fam samples do not match the WAP keep list")
    if len(samples) != 1993:
        raise ValueError(f"{arm}: expected 1,993 WAP samples, found {len(samples)}")

    audit = pd.read_csv(audit_path, sep="\t")
    if audit.shape[0] != 1:
        raise ValueError(f"{arm}: bed audit must contain exactly one data row")
    if int(audit.loc[0, "samples"]) != len(samples):
        raise ValueError(f"{arm}: bed audit sample count disagrees with fam")
    if int(audit.loc[0, "hardcall_differences"]) != 0:
        raise ValueError(f"{arm}: bed audit reports hardcall differences")
    if int(audit.loc[0, "A1_equals_ALT"]) != int(audit.loc[0, "variants"]):
        raise ValueError(f"{arm}: BED A1 is not ALT for every variant")

    variants = pd.read_csv(
        variant_sets_path,
        sep="\t",
        usecols=["ID", "coding_mask", "Gene"],
        dtype=str,
        keep_default_na=False,
    )
    bim_ids = pd.read_csv(
        bim_path,
        sep=r"\s+",
        header=None,
        usecols=[1],
        names=["id"],
        dtype=str,
    )["id"]
    if len(variants) != len(bim_ids):
        raise ValueError(f"{arm}: variant_sets and BED row counts differ")
    if not variants["ID"].is_unique or not bim_ids.is_unique:
        raise ValueError(f"{arm}: variant IDs are not unique")

    # The annotation table is not necessarily in BED row order (the
    # v1_1_exon table sorts chromosomes differently).  Join by ID and
    # reorder masks/genes into the BED row order before indexing genotypes.
    same_order = np.array_equal(variants["ID"].to_numpy(), bim_ids.to_numpy())
    order = None
    if not same_order:
        vs_index = pd.Series(
            np.arange(len(variants), dtype=np.int64), index=variants["ID"].to_numpy()
        )
        ordered = vs_index.reindex(bim_ids)
        if ordered.isna().any():
            raise ValueError(f"{arm}: variant_sets ID set differs from BED bim ID set")
        order = ordered.to_numpy(dtype=np.int64)

    masks = variants["coding_mask"].to_numpy()
    genes = variants["Gene"].to_numpy()
    if order is not None:
        masks = masks[order]
        genes = genes[order]
    group_codes = np.full(len(variants), -1, dtype=np.int8)
    for group_index, group in enumerate(GROUPS):
        hit = np.isin(masks, sorted(GROUP_MASKS[group]))
        if np.any(group_codes[hit] >= 0):
            raise ValueError(f"{arm}: coding-mask groups overlap")
        group_codes[hit] = group_index

    selected = np.flatnonzero(group_codes >= 0)
    selected_groups = group_codes[selected]
    selected_genes = pd.Series(genes[selected]).astype(str).str.strip()
    valid_gene = ~selected_genes.isin(INVALID_GENES)
    sorted_gene_names = np.sort(pd.unique(selected_genes[valid_gene])) if valid_gene.any() else np.array([])
    if sorted_gene_names.size == 0:
        raise ValueError(f"{arm}: no valid gene assignments in the selected sites")
    # Replace invalid gene tokens with a real category before Categorical so
    # pandas does not warn about values outside the category set, then mark
    # those entries as unassigned again.
    category_values = selected_genes.where(valid_gene, sorted_gene_names[0])
    gene_category = pd.Categorical(
        category_values, categories=sorted_gene_names, ordered=True
    )
    gene_idx = gene_category.codes.astype(np.int32)
    gene_idx[~valid_gene.to_numpy()] = -1

    n_samples = len(samples)
    n_bytes = (n_samples + 3) // 4
    bed_size = Path(bed_path).stat().st_size
    expected_size = 3 + len(variants) * n_bytes
    if bed_size != expected_size:
        raise ValueError(
            f"{arm}: BED size {bed_size} does not match "
            f"3 + {len(variants)} variants * {n_bytes} bytes"
        )

    return {
        "arm": arm,
        "samples": samples,
        "n_samples": n_samples,
        "n_bytes": n_bytes,
        "bed_path": str(bed_path),
        "rows": selected.astype(np.int32),
        "groups": selected_groups,
        "gene_idx": gene_idx,
        "gene_names": sorted_gene_names.astype(str),
        "coding_mask_counts": pd.Series(masks).value_counts().to_dict(),
        "n_variants": len(variants),
        "n_variants_bed": len(bim_ids),
        "bim_ids": bim_ids.to_numpy(),
    }


def _arm_group_genes(
    catalog: dict, group_index: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return selected rows, group-specific gene codes, names, and raw group."""
    group_mask = catalog["groups"] == group_index
    rows = catalog["rows"][group_mask]
    raw_genes = catalog["gene_idx"][group_mask]
    valid = raw_genes >= 0
    unique_global = np.unique(raw_genes[valid])
    names = catalog["gene_names"][unique_global]
    mapping = np.full(len(catalog["gene_names"]), -1, dtype=np.int32)
    mapping[unique_global] = np.arange(unique_global.size, dtype=np.int32)
    codes = np.full(raw_genes.shape, -1, dtype=np.int32)
    codes[valid] = mapping[raw_genes[valid]]
    return rows, codes, names, raw_genes


def _hist_summary(hist_all: np.ndarray, hist_gene: np.ndarray, threshold: int) -> tuple[int, int]:
    if threshold == 0:
        return int(hist_all.sum()), int(hist_gene.sum())
    return int(hist_all[threshold:].sum()), int(hist_gene[threshold:].sum())


def _analyze_arm_group(
    *,
    arm: str,
    group: str,
    group_index: int,
    catalog: dict,
    bed_body: np.ndarray,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows, gene_codes, gene_names, _ = _arm_group_genes(catalog, group_index)
    n_samples = catalog["n_samples"]
    n_genes = int(gene_names.size)
    hist_len = n_samples + 1
    hist_all = np.zeros(hist_len, dtype=np.int64)
    hist_gene = np.zeros(hist_len, dtype=np.int64)
    base = np.zeros((n_genes, n_samples), dtype=np.int32)

    n_sites = int(rows.size)
    site_rows = np.empty(n_sites, dtype=np.int32)
    site_gene = np.empty(n_sites, dtype=np.int32)
    site_mac = np.empty(n_sites, dtype=np.int16)
    n_an0 = 0

    for start in range(0, n_sites, BED_CHUNK_ROWS):
        end = min(start + BED_CHUNK_ROWS, n_sites)
        loc = slice(start, end)
        packed = np.asarray(bed_body[rows[loc]])
        _alt, called, mac, minor = _decode_packed_rows(packed, n_samples)
        hist_all += np.bincount(mac, minlength=hist_len)
        valid_gene = gene_codes[loc] >= 0
        if valid_gene.any():
            hist_gene += np.bincount(mac[valid_gene], minlength=hist_len)
            _add_gene_sums(
                base,
                gene_codes[loc][valid_gene],
                minor[valid_gene],
                sign=1,
            )
        site_rows[loc] = rows[loc]
        site_gene[loc] = gene_codes[loc]
        site_mac[loc] = mac.astype(np.int16)
        n_an0 += int(np.count_nonzero(called == 0))

    if int(hist_all.sum()) != n_sites or int(hist_gene.sum()) != int(np.count_nonzero(gene_codes >= 0)):
        raise ValueError(f"{arm} {group}: MAC histogram does not sum to selected sites")

    base_carriers = int(np.count_nonzero(base))
    base_dosage = int(base.sum(dtype=np.int64))

    burden_rows: list[dict] = []
    current = base.copy()
    current_carriers = base_carriers
    current_dosage = base_dosage
    removed_dosage = 0

    def record(threshold: int) -> None:
        variants_all, variants_gene = _hist_summary(hist_all, hist_gene, threshold)
        diff = current != base
        changed_cells = int(np.count_nonzero(diff))
        del diff
        carrier_lost = base_carriers - current_carriers
        dosage_lost = base_dosage - current_dosage
        burden_rows.append(
            {
                "arm": arm,
                "group": group,
                "threshold": threshold,
                "threshold_label": "unfiltered" if threshold == 0 else f"MAC>={threshold}",
                "n_samples": n_samples,
                "n_genes": n_genes,
                "n_variants_all": variants_all,
                "n_variants_gene": variants_gene,
                "n_sites_no_gene": variants_all - variants_gene,
                "carrier_cells_baseline": base_carriers,
                "carrier_cells_threshold": current_carriers,
                "carrier_cells_lost": carrier_lost,
                "carrier_cells_lost_fraction": (
                    carrier_lost / base_carriers if base_carriers else 0.0
                ),
                "total_dosage_baseline": base_dosage,
                "total_dosage_threshold": current_dosage,
                "total_dosage_lost": dosage_lost,
                "total_dosage_lost_fraction": dosage_lost / base_dosage if base_dosage else 0.0,
                "changed_count_cells": changed_cells,
            }
        )

    record(0)

    valid_site = site_gene >= 0
    removal_rows = site_rows[valid_site]
    removal_genes = site_gene[valid_site]
    removal_mac = site_mac[valid_site].astype(np.int32)
    order = np.argsort(removal_mac, kind="stable")
    sorted_rows = removal_rows[order]
    sorted_genes = removal_genes[order]
    sorted_mac = removal_mac[order]

    for mac_value in range(1, 100):
        lo = int(np.searchsorted(sorted_mac, mac_value, side="left"))
        hi = int(np.searchsorted(sorted_mac, mac_value, side="right"))
        for start in range(lo, hi, BED_CHUNK_ROWS):
            end = min(start + BED_CHUNK_ROWS, hi)
            loc = slice(start, end)
            packed = np.asarray(bed_body[sorted_rows[loc]])
            _alt, _called, _mac, minor = _decode_packed_rows(packed, n_samples)
            _add_gene_sums(
                current,
                sorted_genes[loc],
                minor,
                sign=-1,
            )
            removed_dosage += int(minor.sum())
        if mac_value == 2:
            current_carriers = int(np.count_nonzero(current))
            current_dosage = base_dosage - removed_dosage
            record(3)
        elif mac_value >= 3:
            current_carriers = int(np.count_nonzero(current))
            current_dosage = base_dosage - removed_dosage
            record(mac_value + 1)

    if np.any(current < 0):
        raise ValueError(f"{arm} {group}: burden subtraction produced negative dosages")
    if int(current.sum(dtype=np.int64)) != current_dosage:
        raise ValueError(f"{arm} {group}: incremental dosage total disagrees with matrix")

    hist_frame = pd.DataFrame(
        [
            {
                "arm": arm,
                "group": group,
                "mac": mac_value,
                "n_sites_all": int(hist_all[mac_value]),
                "n_sites_gene": int(hist_gene[mac_value]),
            }
            for mac_value in range(hist_len)
        ]
    )
    burden_frame = pd.DataFrame(burden_rows, columns=BASE_COLUMNS)
    burden_frame.attrs["n_sites_all"] = n_sites
    burden_frame.attrs["n_an0"] = n_an0
    burden_frame.attrs["gene_names"] = gene_names
    return hist_frame, burden_frame


def run_arm(
    *,
    arm: str,
    bed_path: str | Path,
    bim_path: str | Path,
    fam_path: str | Path,
    keep_path: str | Path,
    audit_path: str | Path,
    variant_sets_path: str | Path,
    out_dir: str | Path,
    prefix: str = OUTPUT_PREFIX,
) -> None:
    """Analyze one subgenome and write its intermediate hist/burden tables."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    catalog = build_catalog(
        arm=arm,
        bed_path=bed_path,
        bim_path=bim_path,
        fam_path=fam_path,
        keep_path=keep_path,
        audit_path=audit_path,
        variant_sets_path=variant_sets_path,
    )
    n_samples = catalog["n_samples"]
    n_bytes = catalog["n_bytes"]
    bed_body = np.memmap(
        catalog["bed_path"],
        dtype=np.uint8,
        mode="r",
        offset=3,
        shape=(catalog["n_variants"], n_bytes),
    )
    for group_index, group in enumerate(GROUPS):
        hist_frame, burden_frame = _analyze_arm_group(
            arm=arm,
            group=group,
            group_index=group_index,
            catalog=catalog,
            bed_body=bed_body,
        )
        save_df_to_tsv(
            hist_frame,
            out / f"{prefix}.{arm}.{group}.mac_histogram.tsv",
        )
        save_df_to_tsv(
            burden_frame,
            out / f"{prefix}.{arm}.{group}.burden_change.tsv",
            float_format="%.8f",
        )
        print(
            f"SUCCESS arm {arm} group {group}: sites={int(hist_frame['n_sites_all'].sum())} "
            f"genes={int(burden_frame['n_genes'].iloc[0])} "
            f"thresholds={len(THRESHOLDS)} samples={n_samples}",
            flush=True,
        )


def _aggregate_hist(frames: list[pd.DataFrame]) -> pd.DataFrame:
    hist = pd.concat(frames, ignore_index=True)
    arms = ["A", "B", "D"]
    all_rows = []
    for (group, mac), part in hist.groupby(["group", "mac"], sort=False):
        all_rows.append(
            {
                "arm": "All",
                "group": group,
                "mac": int(mac),
                "n_sites_all": int(part["n_sites_all"].sum()),
                "n_sites_gene": int(part["n_sites_gene"].sum()),
            }
        )
    out = pd.concat([hist, pd.DataFrame(all_rows)], ignore_index=True)
    arm_order = pd.CategoricalDtype([*arms, "All"], ordered=True)
    group_order = pd.CategoricalDtype(list(GROUPS), ordered=True)
    out["arm"] = out["arm"].astype(arm_order)
    out["group"] = out["group"].astype(group_order)
    return out.sort_values(["group", "arm", "mac"]).reset_index(drop=True)


def _site_counts_from_hist(hist: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (group, arm), part in hist.groupby(["group", "arm"], sort=False, observed=True):
        all_counts = part.set_index("mac")["n_sites_all"].reindex(range(0, 1994), fill_value=0)
        gene_counts = part.set_index("mac")["n_sites_gene"].reindex(range(0, 1994), fill_value=0)
        all_total = int(all_counts.sum())
        for threshold in (BASELINE_THRESHOLD, *THRESHOLDS):
            if threshold == 0:
                all_retained = all_total
                gene_retained = int(gene_counts.sum())
                label = "unfiltered"
            else:
                all_retained = int(all_counts.iloc[threshold:].sum())
                gene_retained = int(gene_counts.iloc[threshold:].sum())
                label = f"MAC>={threshold}"
            rows.append(
                {
                    "group": group,
                    "arm": arm,
                    "threshold": threshold,
                    "threshold_label": label,
                    "n_sites_all": all_retained,
                    "n_sites_gene": gene_retained,
                    "n_sites_no_gene": all_retained - gene_retained,
                    "removed_sites_vs_unfiltered": all_total - all_retained,
                    "retained_fraction": all_retained / all_total if all_total else 0.0,
                }
            )
    out = pd.DataFrame(rows)
    arm_order = pd.CategoricalDtype(["A", "B", "D", "All"], ordered=True)
    group_order = pd.CategoricalDtype(list(GROUPS), ordered=True)
    out["arm"] = out["arm"].astype(arm_order)
    out["group"] = out["group"].astype(group_order)
    return out.sort_values(["group", "arm", "threshold"]).reset_index(drop=True)


def _aggregate_burden(frames: list[pd.DataFrame]) -> pd.DataFrame:
    burden = pd.concat(frames, ignore_index=True)
    metric_cols = [
        "n_genes",
        "n_variants_all",
        "n_variants_gene",
        "n_sites_no_gene",
        "carrier_cells_baseline",
        "carrier_cells_threshold",
        "carrier_cells_lost",
        "total_dosage_baseline",
        "total_dosage_threshold",
        "total_dosage_lost",
        "changed_count_cells",
    ]
    all_rows = []
    for (group, threshold), part in burden.groupby(["group", "threshold"], sort=False):
        row = {
            "arm": "All",
            "group": group,
            "threshold": int(threshold),
            "threshold_label": "unfiltered" if threshold == 0 else f"MAC>={threshold}",
            "n_samples": int(part["n_samples"].iloc[0]),
        }
        for col in metric_cols:
            row[col] = int(part[col].sum())
        baseline_carriers = row["carrier_cells_baseline"]
        baseline_dosage = row["total_dosage_baseline"]
        row["carrier_cells_lost_fraction"] = (
            row["carrier_cells_lost"] / baseline_carriers if baseline_carriers else 0.0
        )
        row["total_dosage_lost_fraction"] = (
            row["total_dosage_lost"] / baseline_dosage if baseline_dosage else 0.0
        )
        all_rows.append(row)
    out = pd.concat([burden, pd.DataFrame(all_rows)], ignore_index=True)
    arm_order = pd.CategoricalDtype(["A", "B", "D", "All"], ordered=True)
    group_order = pd.CategoricalDtype(list(GROUPS), ordered=True)
    out["arm"] = out["arm"].astype(arm_order)
    out["group"] = out["group"].astype(group_order)
    out = out.sort_values(["group", "arm", "threshold"]).reset_index(drop=True)
    return out[BASE_COLUMNS]


def _plot_bins_frame(hist: pd.DataFrame) -> pd.DataFrame:
    rows = []
    overview = _overview_bins()
    zoom = [(mac, mac, str(mac)) for mac in range(0, 101)]
    for panel, bins in (("overview", overview), ("mac_0_100", zoom)):
        for (group, arm), part in hist.groupby(["group", "arm"], sort=False, observed=True):
            counts = part.set_index("mac")[["n_sites_all", "n_sites_gene"]].reindex(
                range(0, 1994), fill_value=0
            )
            for low, high, label in bins:
                segment = counts.loc[low:high]
                rows.append(
                    {
                        "panel": panel,
                        "group": group,
                        "arm": arm,
                        "bin_label": label,
                        "bin_lower": low,
                        "bin_upper": high,
                        "n_sites_all": int(segment["n_sites_all"].sum()),
                        "n_sites_gene": int(segment["n_sites_gene"].sum()),
                    }
                )
    return pd.DataFrame(rows)


def _stacked_distribution_figure(
    bins: pd.DataFrame,
    panel: str,
    output_path: str | Path,
) -> None:
    data = bins[bins["panel"] == panel]
    arms = ["A", "B", "D"]
    fig, axes = plt.subplots(2, 1, figsize=(14, 10))
    for ax, group in zip(axes, GROUPS):
        group_data = data[(data["group"] == group) & (data["arm"].isin(arms))]
        labels = list(dict.fromkeys(group_data["bin_label"].tolist()))
        x = np.arange(len(labels))
        bottom = np.zeros(len(labels), dtype=np.int64)
        for arm in arms:
            part = group_data[group_data["arm"] == arm].set_index("bin_label")
            values = part.reindex(labels)["n_sites_all"].fillna(0).to_numpy(dtype=np.int64)
            ax.bar(
                x,
                values,
                bottom=bottom,
                width=0.82,
                color=SUBGENOME_COLORS[arm],
                label=f"Subgenome {arm}",
                linewidth=0,
            )
            bottom += values
        total = int(group_data["n_sites_all"].sum())
        ax.set_title(
            f"{GROUP_LABEL[group]} sites: MAC distribution (A+B+D, n={total:,})",
            fontsize=TITLE_FONT_SIZE,
        )
        if panel == "overview":
            ax.set_xticks(x)
            ax.set_xticklabels(labels, rotation=35, ha="right", fontsize=TICK_FONT_SIZE)
            ax.set_xlabel("Minor allele count (MAC), explicit unequal-width bins",
                          fontsize=X_LABEL_FONT_SIZE)
        else:
            ax.set_xticks(np.arange(0, 101, 5))
            ax.set_xticklabels([str(v) for v in range(0, 101, 5)], fontsize=TICK_FONT_SIZE)
            ax.set_xlim(-0.6, 100.6)
            ax.set_xlabel("Minor allele count (MAC)", fontsize=X_LABEL_FONT_SIZE)
            ax.set_ylabel("Number of sites (absolute count)", fontsize=Y_LABEL_FONT_SIZE)
        ax.set_ylabel("Number of sites (absolute count)", fontsize=Y_LABEL_FONT_SIZE)
        ax.tick_params(axis="y", labelsize=TICK_FONT_SIZE)
        ax.grid(axis="y", color="#e6e6e6", linewidth=0.6, zorder=0)
        ax.set_axisbelow(True)

    # Build a clean shared legend below the panels (not over any labels).
    handles = [
        plt.Rectangle((0, 0), 1, 1, color=SUBGENOME_COLORS[a], label=f"Subgenome {a}")
        for a in arms
    ]
    fig.legend(
        handles=handles,
        loc="lower center",
        ncol=3,
        frameon=False,
        fontsize=LEGEND_FONT_SIZE,
        bbox_to_anchor=(0.5, 0.01),
    )
    fig.subplots_adjust(left=0.08, right=0.98, top=0.94, bottom=0.14, hspace=0.38)
    save_figure(fig, output_path, pdf=False)
    plt.close(fig)


def _plot_site_retention(site_counts: pd.DataFrame, output_path: str | Path) -> None:
    fig, axes = plt.subplots(2, 1, figsize=(12, 9))
    arm_styles = {
        "A": ("Subgenome A", 1.4),
        "B": ("Subgenome B", 1.4),
        "D": ("Subgenome D", 1.4),
        "All": ("A+B+D", 2.2),
    }
    for ax, group in zip(axes, GROUPS):
        part = site_counts[(site_counts["group"] == group) & (site_counts["threshold"] > 0)]
        for arm in ["A", "B", "D", "All"]:
            arm_part = part[part["arm"] == arm].sort_values("threshold")
            if arm == "All":
                ax.plot(
                    arm_part["threshold"],
                    arm_part["n_sites_all"],
                    color="#222222",
                    linewidth=arm_styles[arm][1],
                    label=arm_styles[arm][0],
                )
            else:
                ax.plot(
                    arm_part["threshold"],
                    arm_part["n_sites_all"],
                    color=SUBGENOME_COLORS[arm],
                    linewidth=arm_styles[arm][1],
                    label=arm_styles[arm][0],
                )
        total_base = int(
            site_counts[(site_counts["group"] == group) & (site_counts["arm"] == "All")][
                "n_sites_all"
            ].iloc[0]
        )
        ax.set_title(
            f"{GROUP_LABEL[group]} sites retained by MAC threshold "
            f"(baseline n={total_base:,})",
            fontsize=TITLE_FONT_SIZE,
        )
        ax.set_xlabel("MAC threshold (retain MAC >= threshold)", fontsize=X_LABEL_FONT_SIZE)
        ax.set_ylabel("Number of sites (absolute count)", fontsize=Y_LABEL_FONT_SIZE)
        ax.set_xlim(2, 101)
        ax.tick_params(labelsize=TICK_FONT_SIZE)
        ax.grid(axis="y", color="#e6e6e6", linewidth=0.6)
        ax.legend(frameon=False, fontsize=LEGEND_FONT_SIZE)
    fig.tight_layout()
    save_figure(fig, output_path, pdf=False)
    plt.close(fig)


def _plot_burden_change(burden: pd.DataFrame, output_path: str | Path) -> None:
    fig, axes = plt.subplots(2, 1, figsize=(12, 9))
    for ax, group in zip(axes, GROUPS):
        part = burden[
            (burden["group"] == group)
            & (burden["arm"] == "All")
            & (burden["threshold"] > 0)
        ].sort_values("threshold")
        ax.plot(
            part["threshold"],
            part["carrier_cells_lost_fraction"] * 100,
            color="#D55E00",
            linewidth=2.0,
            label="Carrier cells lost",
        )
        ax.plot(
            part["threshold"],
            part["total_dosage_lost_fraction"] * 100,
            color="#0072B2",
            linewidth=2.0,
            label="Total dosage lost",
        )
        ax.set_title(
            f"{GROUP_LABEL[group]}: burden genotype change vs unfiltered baseline "
            "(A+B+D, WAP)",
            fontsize=TITLE_FONT_SIZE,
        )
        ax.set_xlabel("MAC threshold (retain MAC >= threshold)", fontsize=X_LABEL_FONT_SIZE)
        ax.set_ylabel("Lost vs unfiltered baseline (%)", fontsize=Y_LABEL_FONT_SIZE)
        ax.set_xlim(2, 101)
        ax.set_ylim(bottom=0)
        ax.tick_params(labelsize=TICK_FONT_SIZE)
        ax.grid(axis="y", color="#e6e6e6", linewidth=0.6)
        ax.legend(frameon=False, fontsize=LEGEND_FONT_SIZE)
    fig.tight_layout()
    save_figure(fig, output_path, pdf=False)
    plt.close(fig)


def _validation_rows(
    *,
    hist: pd.DataFrame,
    site_counts: pd.DataFrame,
    burden: pd.DataFrame,
    bins: pd.DataFrame,
    png_paths: list[Path],
) -> pd.DataFrame:
    rows: list[dict] = []

    def add(check: str, observed, expected, passed: bool) -> None:
        rows.append(
            {
                "check": check,
                "observed": observed,
                "expected": expected,
                "pass": bool(passed),
            }
        )

    add("arms_analyzed", hist["arm"].nunique() - 1, 3, hist["arm"].nunique() - 1 == 3)
    add("groups_analyzed", hist["group"].nunique(), 2, hist["group"].nunique() == 2)
    add("samples_per_arm", int(burden["n_samples"].iloc[0]), 1993, int(burden["n_samples"].iloc[0]) == 1993)
    per_arm_group_rows = int(
        (burden[burden["arm"] != "All"]["threshold"] > 0).sum() / 6
    )
    add(
        "threshold_rows_per_arm_group",
        per_arm_group_rows,
        98,
        per_arm_group_rows == 98,
    )
    grid = tuple(sorted(set(burden["threshold"].unique()) - {0}))
    add("threshold_grid_present", grid, THRESHOLDS, grid == THRESHOLDS)

    hist_ok = True
    burden_ok = True
    for (arm, group), part in hist[hist["arm"] != "All"].groupby(["arm", "group"], observed=True):
        baseline = burden[
            (burden["arm"] == arm)
            & (burden["group"] == group)
            & (burden["threshold"] == 0)
        ]
        if baseline.empty:
            hist_ok = False
            continue
        total = int(part["n_sites_all"].sum())
        total_gene = int(part["n_sites_gene"].sum())
        hist_ok &= total == int(baseline["n_variants_all"].iloc[0])
        hist_ok &= total_gene == int(baseline["n_variants_gene"].iloc[0])
        hist_ok &= bool((part["n_sites_gene"] <= part["n_sites_all"]).all())
        b = burden[(burden["arm"] == arm) & (burden["group"] == group)].sort_values("threshold")
        burden_ok &= bool(b["carrier_cells_threshold"].is_monotonic_decreasing)
        burden_ok &= bool(b["total_dosage_threshold"].is_monotonic_decreasing)
        burden_ok &= bool((b["carrier_cells_lost"] >= 0).all())
        burden_ok &= bool((b["total_dosage_lost"] >= 0).all())
        burden_ok &= int(b["changed_count_cells"].iloc[0]) == 0
        burden_ok &= int(b["carrier_cells_lost"].iloc[0]) == 0
        burden_ok &= int(b["total_dosage_lost"].iloc[0]) == 0
    add("hist_matches_burden_baseline_counts", bool(hist_ok), True, bool(hist_ok))
    add("burden_threshold_monotonic_and_baseline_zero", bool(burden_ok), True, bool(burden_ok))

    site_ok = True
    for (group, arm), part in site_counts.groupby(["group", "arm"], observed=True):
        part = part.sort_values("threshold")
        msites = part[part["threshold"] > 0]["n_sites_all"]
        site_ok &= bool(msites.is_monotonic_decreasing)
        base = int(part[part["threshold"] == 0]["n_sites_all"].iloc[0])
        site_ok &= bool((part["n_sites_all"] <= base).all())
    add("site_counts_monotonic_with_threshold", bool(site_ok), True, bool(site_ok))

    all_ok = True
    for group in GROUPS:
        for threshold in (0, 3, 50, 100):
            total = int(
                site_counts[
                    (site_counts["group"] == group)
                    & (site_counts["arm"] == "All")
                    & (site_counts["threshold"] == threshold)
                ]["n_sites_all"].iloc[0]
            )
            arms_total = int(
                site_counts[
                    (site_counts["group"] == group)
                    & (site_counts["arm"].isin(["A", "B", "D"]))
                    & (site_counts["threshold"] == threshold)
                ]["n_sites_all"].sum()
            )
            all_ok &= total == arms_total
    add("all_arm_site_counts_equal_sum_of_arms", bool(all_ok), True, bool(all_ok))

    bins_ok = True
    for panel in ("overview", "mac_0_100"):
        for group in GROUPS:
            for arm in ("A", "B", "D", "All"):
                expected = int(
                    hist[
                        (hist["group"] == group)
                        & (hist["arm"] == arm)
                        & (
                            (hist["mac"] <= 1993)
                            if panel == "overview"
                            else (hist["mac"] <= 100)
                        )
                    ]["n_sites_all"].sum()
                )
                observed = int(
                    bins[
                        (bins["panel"] == panel)
                        & (bins["group"] == group)
                        & (bins["arm"] == arm)
                    ]["n_sites_all"].sum()
                )
                bins_ok &= expected == observed
    add("plot_bin_counts_sum_to_hist", bool(bins_ok), True, bool(bins_ok))

    add("png_plots_written", len(png_paths), 4, len(png_paths) == 4)
    add("png_files_nonempty", all(p.exists() and p.stat().st_size > 0 for p in png_paths), True, all(p.exists() and p.stat().st_size > 0 for p in png_paths))
    return pd.DataFrame(rows)


def _methods_frame() -> pd.DataFrame:
    rows = [
        ("data_source", "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_1_exon"),
        ("sample_set", "WAP 1,993 samples from sample/assoc.common.keep; BED fam samples matched the keep list"),
        ("genotypes", "analysis_input/{A,B,D}.analysis.{bed,bim,fam}; all retained samples; BED A1=ALT verified by the bed audit; missing calls excluded from allele counts and treated as zero dosage"),
        ("coding_groups", "LoF = coding_mask plof_high; protein-altering = non-LoF coding_mask in {protein_altering, mis_consensus, mis_severe}; groups are disjoint"),
        ("baseline", "unfiltered threshold 0: all selected sites in the group, including MAC 0 sites; no existing rare mask is applied"),
        ("site_thresholds", "every integer MAC >= 3 through 100 inclusive; site counts use all selected sites; burden uses sites with a valid gene"),
        ("mac_definition", "MAC = min(ALT allele count, REF allele count) from called genotypes in the 1,993-sample WAP BED"),
        ("burden_genotype", "per-gene x per-sample unweighted COUNT of minor-allele dosages (0,1,2; missing=0); carrier = COUNT>0"),
        ("burden_change", "compared with the unfiltered baseline; carrier_cells_lost = baseline carrier gene-sample cells minus filtered carrier cells; total_dosage_lost = baseline minus filtered dosage; changed_count_cells counts gene-sample cells whose COUNT changed"),
        ("outputs", "PNG plots only; no PDF is written by this run"),
        ("source_outputs", "read-only inputs; no existing run, flow, published output, or dataset was overwritten"),
    ]
    return pd.DataFrame(rows, columns=["parameter", "value"])


def run_aggregate(
    input_glob: str | Path,
    out_dir: str | Path,
    prefix: str = OUTPUT_PREFIX,
) -> None:
    """Combine the three arm outputs, write final tables and PNG plots."""
    files = sorted(Path(item) for item in glob.glob(str(input_glob)))
    if not files:
        raise ValueError(f"No intermediate files matched {input_glob}")
    hist_frames: list[pd.DataFrame] = []
    burden_frames: list[pd.DataFrame] = []
    for path in files:
        name = path.name
        if name.endswith(".mac_histogram.tsv"):
            hist_frames.append(pd.read_csv(path, sep="\t"))
        elif name.endswith(".burden_change.tsv"):
            burden_frames.append(pd.read_csv(path, sep="\t"))
    if len(hist_frames) != 6 or len(burden_frames) != 6:
        raise ValueError(
            f"Expected six arm/group histograms and six burden tables, "
            f"found {len(hist_frames)} and {len(burden_frames)}"
        )

    hist = _aggregate_hist(hist_frames)
    site_counts = _site_counts_from_hist(hist)
    burden = _aggregate_burden(burden_frames)
    bins = _plot_bins_frame(hist)

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    save_df_to_tsv(hist, out / f"{prefix}.mac_histogram.tsv")
    save_df_to_tsv(site_counts, out / f"{prefix}.site_counts_by_threshold.tsv", float_format="%.8f")
    save_df_to_tsv(burden, out / f"{prefix}.burden_change_summary.tsv", float_format="%.8f")
    save_df_to_tsv(bins, out / f"{prefix}.mac_distribution_bins.tsv")

    png_overview = out / f"{prefix}.mac_distribution_overview.png"
    png_zoom = out / f"{prefix}.mac_distribution_0_100.png"
    png_retention = out / f"{prefix}.site_retention.png"
    png_burden = out / f"{prefix}.burden_change.png"
    _stacked_distribution_figure(bins, "overview", png_overview)
    _stacked_distribution_figure(bins, "mac_0_100", png_zoom)
    _plot_site_retention(site_counts, png_retention)
    _plot_burden_change(burden, png_burden)

    png_paths = [png_overview, png_zoom, png_retention, png_burden]
    validation = _validation_rows(
        hist=hist,
        site_counts=site_counts,
        burden=burden,
        bins=bins,
        png_paths=png_paths,
    )
    if not bool(validation["pass"].all()):
        failed = validation.loc[~validation["pass"], "check"].tolist()
        raise ValueError(f"Validation failed: {failed}")
    save_df_to_tsv(validation, out / f"{prefix}.validation.tsv")
    save_df_to_tsv(_methods_frame(), out / f"{prefix}.methods.tsv")
    print(
        f"SUCCESS aggregate: groups={len(GROUPS)} arms=3 thresholds={len(THRESHOLDS)} "
        f"png={len(png_paths)} tables=6",
        flush=True,
    )
