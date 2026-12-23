"""Full-sample v1_1_exon coding-mask MAC filters and WAP burden changes.

Site-level MAC is computed across all samples of each arm's full v1_1_exon
pfile (A/B 5,470 samples, D 5,270 samples), while the burden genotype matrix
is the existing 1,993-sample WAP common matrix.  Coding masks are joined to
the WAP BED row order through ``{A,B,D}.variant_sets.tsv``.  For every integer
threshold MAC >= 3 through 100 the script records site counts and per-gene x
per-sample COUNT/carrier burden changes relative to the unfiltered baseline.

Only PNG plots are written; no PDF is created by this module.
"""

from __future__ import annotations

import glob
from pathlib import Path
import subprocess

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
from genetics.genomics.variant.v1_1_exon_mac_burden import (
    BASE_COLUMNS,
    BASELINE_THRESHOLD,
    BED_CHUNK_ROWS,
    GROUPS,
    GROUP_LABEL,
    GROUP_MASKS,
    THRESHOLDS,
    _add_gene_sums,
    _aggregate_burden,
    _aggregate_hist,
    _arm_group_genes,
    _decode_packed_rows,
    _hist_summary,
    build_catalog,
)

OUTPUT_PREFIX = "v1_1_exon_mac_burden_full"
HIST_COLUMNS = ["arm", "group", "mac", "n_sites_all", "n_sites_gene"]
# Mathematical full-sample maxima for the three pfiles; used only to check
# that the PLINK2 counts are plausible for the arm.
EXPECTED_FULL_SAMPLES = {"A": 5470, "B": 5470, "D": 5270}


def _read_psam_ids(path: str | Path) -> list[str]:
    ids: list[str] = []
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            text = line.strip()
            if text and not text.startswith("#"):
                ids.append(text.split()[0])
    return ids


def write_selected_ids(variant_sets_path: str | Path, out_path: str | Path) -> int:
    """Write IDs of the two disjoint coding groups in annotation-table order."""
    variants = pd.read_csv(
        variant_sets_path,
        sep="\t",
        usecols=["ID", "coding_mask"],
        dtype=str,
        keep_default_na=False,
    )
    selected = np.zeros(len(variants), dtype=bool)
    for masks in GROUP_MASKS.values():
        selected |= variants["coding_mask"].isin(sorted(masks)).to_numpy()
    ids = variants.loc[selected, "ID"].astype(str)
    if not ids.is_unique:
        raise ValueError(f"{variant_sets_path}: selected variant IDs are not unique")
    Path(out_path).write_text("\n".join(ids) + ("\n" if len(ids) else ""), encoding="utf-8")
    return int(len(ids))


def _read_full_mac_counts(path: str | Path) -> pd.DataFrame:
    """Read PLINK2 --freq counts output and derive full-sample MAC."""
    work = pd.read_csv(
        path,
        sep="\t",
        usecols=["ID", "ALT_CTS", "OBS_CT"],
        dtype={"ID": str},
        keep_default_na=False,
    )
    if not work["ID"].is_unique:
        raise ValueError(f"{path}: duplicate variant IDs in PLINK2 counts")
    alt = pd.to_numeric(work["ALT_CTS"], errors="raise").to_numpy(dtype=np.int64)
    obs = pd.to_numeric(work["OBS_CT"], errors="raise").to_numpy(dtype=np.int64)
    # PLINK2 .acount OBS_CT is the number of allele observations (2*n_called
    # for diploid calls), not the number of samples.  Thus AN=OBS_CT here.
    an = obs
    if np.any(alt < 0) or np.any(alt > an):
        raise ValueError(f"{path}: ALT_CTS outside [0, OBS_CT]")
    work = work.assign(
        AN=an,
        REF_CTS=an - alt,
        MAC=np.minimum(alt, an - alt),
    )
    return work[["ID", "ALT_CTS", "OBS_CT", "AN", "REF_CTS", "MAC"]]


def _compute_full_counts(
    *,
    arm: str,
    pgen_path: str | Path,
    pvar_path: str | Path,
    psam_path: str | Path,
    variant_sets_path: str | Path,
    selected_ids_path: str | Path,
    out_prefix: str | Path,
    threads: int,
    memory_mb: int = 22000,
) -> Path:
    """Run PLINK2 on all samples of one arm and return its .acount path."""
    pgen = Path(pgen_path).resolve()
    pvar = Path(pvar_path).resolve()
    psam = Path(psam_path).resolve()
    prefix = pgen.with_suffix("")
    if pvar.with_suffix("") != prefix or psam.with_suffix("") != prefix:
        link_prefix = Path(out_prefix).resolve().with_suffix("")
        for ext, source in ((".pgen", pgen), (".pvar", pvar), (".psam", psam)):
            link = link_prefix.with_suffix(ext)
            if not link.exists():
                link.symlink_to(source)
        prefix = link_prefix
    Path(out_prefix).resolve().parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        "plink2",
        "--pfile",
        str(prefix),
        "--extract",
        str(Path(selected_ids_path).resolve()),
        "--freq",
        "counts",
        "--threads",
        str(int(threads)),
        "--memory",
        str(int(memory_mb)),
        "--out",
        str(Path(out_prefix).resolve()),
    ]
    subprocess.run(cmd, check=True)
    counts_path = Path(str(Path(out_prefix).resolve()) + ".acount")
    if not counts_path.exists():
        raise ValueError(f"{arm}: PLINK2 did not write {counts_path}")
    return counts_path


def _load_full_mac_for_catalog(catalog: dict, counts_path: str | Path) -> tuple[np.ndarray, int]:
    """Map full-sample MAC onto catalog selected rows in BED bim order."""
    counts = _read_full_mac_counts(counts_path)
    counts_by_id = pd.Series(
        counts["MAC"].to_numpy(dtype=np.int32),
        index=counts["ID"].astype(str).to_numpy(),
    )
    selected_ids = pd.Series(catalog["bim_ids"][catalog["rows"]].astype(str))
    mapped = counts_by_id.reindex(selected_ids)
    n_missing = int(mapped.isna().sum())
    # PLINK2 may omit an all-missing/extraction-absent variant; such a site has
    # no called genotype and MAC=0, matching the definition.
    mapped = mapped.fillna(0).astype(np.int32)
    if n_missing:
        print(f"WARN {catalog['arm']}: {n_missing} selected sites absent from PLINK2 counts; MAC=0", flush=True)
    # Build a BED-row-indexed array so group code can subset by BED row directly.
    mac_by_row = np.zeros(catalog["n_variants"], dtype=np.int32)
    mac_by_row[catalog["rows"]] = mapped.to_numpy(dtype=np.int32)
    return mac_by_row, n_missing


def _overview_bins(max_mac: int) -> list[tuple[int, int, str]]:
    bins: list[tuple[int, int, str]] = [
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
        (1001, 2000, "1001-2000"),
    ]
    if max_mac > 2000:
        bins.append((2001, max_mac, f"2001-{max_mac}"))
    return bins


def _analyze_arm_group_full(
    *,
    arm: str,
    group: str,
    group_index: int,
    catalog: dict,
    bed_body: np.ndarray,
    mac_by_row: np.ndarray,
    max_mac: int,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows, gene_codes, gene_names, _ = _arm_group_genes(catalog, group_index)
    n_samples = catalog["n_samples"]
    n_genes = int(gene_names.size)
    hist_len = int(max_mac) + 1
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
        _alt, called, _wap_mac, minor = _decode_packed_rows(packed, n_samples)
        mac_chunk = mac_by_row[rows[loc]].astype(np.int32)
        if np.any(mac_chunk < 0):
            raise ValueError(f"{arm} {group}: negative full-sample MAC")
        if np.any(mac_chunk > max_mac):
            raise ValueError(f"{arm} {group}: full-sample MAC exceeds sample maximum")
        # A full-sample MAC=0 site is monomorphic/missing in all full samples,
        # hence also has zero minor-allele dosage in its WAP subset.
        if np.any(minor[mac_chunk == 0] != 0):
            raise ValueError(f"{arm} {group}: MAC0 site has nonzero WAP minor dosage")
        hist_all += np.bincount(mac_chunk, minlength=hist_len)
        valid_gene = gene_codes[loc] >= 0
        if valid_gene.any():
            hist_gene += np.bincount(mac_chunk[valid_gene], minlength=hist_len)
            _add_gene_sums(
                base,
                gene_codes[loc][valid_gene],
                minor[valid_gene],
                sign=1,
            )
        site_rows[loc] = rows[loc]
        site_gene[loc] = gene_codes[loc]
        site_mac[loc] = mac_chunk.astype(np.int16)
        n_an0 += int(np.count_nonzero(called == 0))

    if int(hist_all.sum()) != n_sites or int(hist_gene.sum()) != int(np.count_nonzero(gene_codes >= 0)):
        raise ValueError(f"{arm} {group}: full-MAC histogram does not sum to selected sites")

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

    for mac_value in range(0, 100):
        lo = int(np.searchsorted(sorted_mac, mac_value, side="left"))
        hi = int(np.searchsorted(sorted_mac, mac_value, side="right"))
        for start in range(lo, hi, BED_CHUNK_ROWS):
            end = min(start + BED_CHUNK_ROWS, hi)
            loc = slice(start, end)
            packed = np.asarray(bed_body[sorted_rows[loc]])
            _alt, _called, _wap_mac, minor = _decode_packed_rows(packed, n_samples)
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


def run_arm_full(
    *,
    arm: str,
    pgen_path: str | Path,
    pvar_path: str | Path,
    psam_path: str | Path,
    bed_path: str | Path,
    bim_path: str | Path,
    fam_path: str | Path,
    keep_path: str | Path,
    audit_path: str | Path,
    variant_sets_path: str | Path,
    out_dir: str | Path,
    prefix: str = OUTPUT_PREFIX,
    full_counts_path: str | Path | None = None,
    threads: int = 2,
    memory_mb: int = 22000,
) -> None:
    """Analyze one arm: full-sample MAC thresholds, WAP burden genotypes."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    if full_counts_path is None:
        selected_ids = out / f"{arm}.selected_ids.txt"
        write_selected_ids(variant_sets_path, selected_ids)
        full_counts_path = _compute_full_counts(
            arm=arm,
            pgen_path=pgen_path,
            pvar_path=pvar_path,
            psam_path=psam_path,
            variant_sets_path=variant_sets_path,
            selected_ids_path=selected_ids,
            out_prefix=out / f"{arm}.full_counts",
            threads=threads,
            memory_mb=memory_mb,
        )
    full_samples = _read_psam_ids(psam_path)
    if len(full_samples) != len(set(full_samples)):
        raise ValueError(f"{arm}: duplicate full-pfile sample IDs")
    n_samples_full = len(full_samples)
    expected = EXPECTED_FULL_SAMPLES.get(arm)
    if expected is not None and n_samples_full != expected:
        raise ValueError(
            f"{arm}: full pfile sample count {n_samples_full} != expected {expected}"
        )

    catalog = build_catalog(
        arm=arm,
        bed_path=bed_path,
        bim_path=bim_path,
        fam_path=fam_path,
        keep_path=keep_path,
        audit_path=audit_path,
        variant_sets_path=variant_sets_path,
    )
    n_bytes = catalog["n_bytes"]
    bed_body = np.memmap(
        catalog["bed_path"],
        dtype=np.uint8,
        mode="r",
        offset=3,
        shape=(catalog["n_variants"], n_bytes),
    )
    mac_by_row, n_missing_counts = _load_full_mac_for_catalog(catalog, full_counts_path)
    max_mac = n_samples_full
    if int(mac_by_row.max(initial=0)) > max_mac:
        raise ValueError(f"{arm}: full-sample MAC exceeds full sample count {max_mac}")

    for group_index, group in enumerate(GROUPS):
        hist_frame, burden_frame = _analyze_arm_group_full(
            arm=arm,
            group=group,
            group_index=group_index,
            catalog=catalog,
            bed_body=bed_body,
            mac_by_row=mac_by_row,
            max_mac=max_mac,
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
            f"thresholds={len(THRESHOLDS)} wap_samples={catalog['n_samples']} "
            f"full_samples={n_samples_full} counts_missing={n_missing_counts}",
            flush=True,
        )


def _site_counts_from_hist(hist: pd.DataFrame) -> pd.DataFrame:
    rows = []
    max_mac = int(hist["mac"].max())
    for (group, arm), part in hist.groupby(["group", "arm"], sort=False, observed=True):
        all_counts = part.set_index("mac")["n_sites_all"].reindex(
            range(0, max_mac + 1), fill_value=0
        )
        gene_counts = part.set_index("mac")["n_sites_gene"].reindex(
            range(0, max_mac + 1), fill_value=0
        )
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


def _plot_bins_frame(hist: pd.DataFrame) -> pd.DataFrame:
    max_mac = int(hist["mac"].max())
    rows = []
    zoom = [(mac, mac, str(mac)) for mac in range(0, 101)]
    for panel, bins in (("overview", _overview_bins(max_mac)), ("mac_0_100", zoom)):
        for (group, arm), part in hist.groupby(["group", "arm"], sort=False, observed=True):
            counts = part.set_index("mac")[["n_sites_all", "n_sites_gene"]].reindex(
                range(0, max_mac + 1), fill_value=0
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
        suffix = f"n={total:,}" if panel == "overview" else f"n={total:,} shown"
        ax.set_title(
            f"{GROUP_LABEL[group]} sites: full-sample MAC distribution (A+B+D, {suffix})",
            fontsize=TITLE_FONT_SIZE,
        )
        if panel == "overview":
            ax.set_xticks(x)
            ax.set_xticklabels(labels, rotation=35, ha="right", fontsize=TICK_FONT_SIZE)
            ax.set_xlabel(
                "Minor allele count (MAC) in all v1_1_exon samples, explicit unequal-width bins",
                fontsize=X_LABEL_FONT_SIZE,
            )
        else:
            ax.set_xticks(np.arange(0, 101, 5))
            ax.set_xticklabels([str(v) for v in range(0, 101, 5)], fontsize=TICK_FONT_SIZE)
            ax.set_xlim(-0.6, 100.6)
            ax.set_xlabel(
                "Minor allele count (MAC) in all v1_1_exon samples",
                fontsize=X_LABEL_FONT_SIZE,
            )
        ax.set_ylabel("Number of sites (absolute count)", fontsize=Y_LABEL_FONT_SIZE)
        ax.tick_params(axis="y", labelsize=TICK_FONT_SIZE)
        ax.grid(axis="y", color="#e6e6e6", linewidth=0.6, zorder=0)
        ax.set_axisbelow(True)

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
    fig.subplots_adjust(left=0.08, right=0.98, top=0.94, bottom=0.16, hspace=0.38)
    save_figure(fig, output_path, pdf=False)
    plt.close(fig)


def _plot_site_retention(site_counts: pd.DataFrame, output_path: str | Path) -> None:
    fig, axes = plt.subplots(2, 1, figsize=(12, 9))
    for ax, group in zip(axes, GROUPS):
        part = site_counts[(site_counts["group"] == group) & (site_counts["threshold"] > 0)]
        for arm in ["A", "B", "D", "All"]:
            arm_part = part[part["arm"] == arm].sort_values("threshold")
            if arm == "All":
                ax.plot(
                    arm_part["threshold"],
                    arm_part["n_sites_all"],
                    color="#222222",
                    linewidth=2.2,
                    label="A+B+D",
                )
            else:
                ax.plot(
                    arm_part["threshold"],
                    arm_part["n_sites_all"],
                    color=SUBGENOME_COLORS[arm],
                    linewidth=1.4,
                    label=f"Subgenome {arm}",
                )
        total_base = int(
            site_counts[(site_counts["group"] == group) & (site_counts["arm"] == "All")][
                "n_sites_all"
            ].iloc[0]
        )
        ax.set_title(
            f"{GROUP_LABEL[group]} sites retained by full-sample MAC threshold "
            f"(baseline n={total_base:,})",
            fontsize=TITLE_FONT_SIZE,
        )
        ax.set_xlabel(
            "MAC threshold in all v1_1_exon samples (retain MAC >= threshold)",
            fontsize=X_LABEL_FONT_SIZE,
        )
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
            f"{GROUP_LABEL[group]}: WAP burden genotype change vs unfiltered baseline "
            "(A+B+D, 1,993 samples)",
            fontsize=TITLE_FONT_SIZE,
        )
        ax.set_xlabel(
            "Full-sample MAC threshold (retain MAC >= threshold)",
            fontsize=X_LABEL_FONT_SIZE,
        )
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
    add("wap_samples_per_arm", int(burden["n_samples"].iloc[0]), 1993, int(burden["n_samples"].iloc[0]) == 1993)
    per_arm_group_rows = int((burden[burden["arm"] != "All"]["threshold"] > 0).sum() / 6)
    add("threshold_rows_per_arm_group", per_arm_group_rows, 98, per_arm_group_rows == 98)
    grid = sorted(set(burden["threshold"].unique()) - {0})
    add(
        "threshold_grid_present",
        "every integer 3-100 inclusive",
        f"{len(THRESHOLDS)} thresholds",
        bool(len(grid) == 98 and grid == list(THRESHOLDS)),
    )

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
    max_mac = int(hist["mac"].max())
    for panel in ("overview", "mac_0_100"):
        for group in GROUPS:
            for arm in ("A", "B", "D", "All"):
                expected = int(
                    hist[
                        (hist["group"] == group)
                        & (hist["arm"] == arm)
                        & (
                            (hist["mac"] <= max_mac)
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
    add(
        "png_files_nonempty",
        all(p.exists() and p.stat().st_size > 0 for p in png_paths),
        True,
        all(p.exists() and p.stat().st_size > 0 for p in png_paths),
    )
    return pd.DataFrame(rows)


def _methods_frame() -> pd.DataFrame:
    rows = [
        ("data_source", "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_1_exon"),
        ("full_sample_set", "all samples in each arm full v1_1_exon pfile: A 5,470, B 5,470, D 5,270"),
        ("mac_definition", "MAC = min(ALT allele count, REF allele count) across all samples in each arm full pfile, from PLINK2 --freq counts; OBS_CT is the number of allele observations (AN = OBS_CT)"),
        ("site_mask", "LoF = coding_mask plof_high; protein-altering = non-LoF coding_mask in {protein_altering, mis_consensus, mis_severe}; groups disjoint; annotations joined to BED row order by ID"),
        ("baseline", "unfiltered threshold 0: all selected sites in the group, including full-sample MAC 0 sites; no existing rare mask is applied"),
        ("site_thresholds", "every integer full-sample MAC >= 3 through 100 inclusive; site counts use all selected sites"),
        ("wap_burden_sample_set", "WAP 1,993 samples from sample/assoc.common.keep; BED fam samples matched the keep list"),
        ("burden_genotypes", "analysis_input/{A,B,D}.analysis.{bed,bim,fam}; BED A1=ALT verified by the bed audit; missing calls excluded from allele counts and treated as zero dosage"),
        ("burden_genotype", "per-gene x per-sample unweighted COUNT of minor-allele dosages (0,1,2; missing=0); carrier = COUNT>0"),
        ("burden_change", "compared with the unfiltered baseline; carrier_cells_lost = baseline carrier gene-sample cells minus filtered carrier cells; total_dosage_lost = baseline minus filtered dosage; changed_count_cells counts gene-sample cells whose COUNT changed"),
        ("outputs", "PNG plots only; no PDF is written by this run"),
        ("source_outputs", "read-only inputs; no existing run, flow, published output, dataset, or 69run PDF was overwritten"),
    ]
    return pd.DataFrame(rows, columns=["parameter", "value"])


def run_aggregate(
    input_glob: str | Path,
    out_dir: str | Path,
    prefix: str = OUTPUT_PREFIX,
) -> None:
    """Combine the three full-sample-MAC arm outputs, write final outputs."""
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
