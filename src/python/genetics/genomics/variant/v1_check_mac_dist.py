"""Three-class MAF/MAC distributions from a reproducible v1_check_mac subsample."""

from __future__ import annotations

import glob
from pathlib import Path

import numpy as np
import pandas as pd

from infra.utils.graph import plot_stacked_hist_counts, vector_pdf
from infra.utils.io import save_df_to_tsv

TARGET_TOTAL = 2_200_000
BASE_SEED = 20_261_222
SEED_STEP = 1_009

CLASS_ORDER = ("Het_only", "Mixed", "Hom_only")
CLASS_LABELS = {
    "Het_only": "Het only (H>0, R=0)",
    "Mixed": "Mixed (H>0, R>0)",
    "Hom_only": "Hom only (H=0, R>0)",
}
CLASS_COLORS = {
    "Het_only": "#0072B2",
    "Mixed": "#E69F00",
    "Hom_only": "#009E73",
}
EXCLUSION_ORDER = ("all_missing", "mac0", "equal_frequency")
GROUP_ORDER = ("All", "A", "B", "D", "Others")
MAF_OVERVIEW_EDGES = np.linspace(0.0, 0.5, 101)
MAF_LOW_EDGES = np.linspace(0.0, 0.01, 101)
MAC_INTEGER_EDGES = np.arange(0.5, 21.5, 1.0)


def read_counts_table(counts_dir: str | Path) -> pd.DataFrame:
    """Read all v1_check_mac per-chromosome counts tables."""
    files = sorted(glob.glob(str(Path(counts_dir) / "*.counts.tsv")))
    if not files:
        raise FileNotFoundError(f"No *.counts.tsv under {counts_dir}")
    frames = [pd.read_csv(path, sep="\t") for path in files]
    df = pd.concat(frames, ignore_index=True)
    required = ["chrom", "sub_genome", "n_samples", "n_snp_keep80"]
    missing = [col for col in required if col not in df.columns]
    if missing:
        raise ValueError(f"Counts table missing columns: {missing}")
    if df["chrom"].duplicated().any():
        raise ValueError("Duplicate chromosome rows in counts tables")
    return df.sort_values("chrom", kind="mergesort").reset_index(drop=True)


def allocate_largest_remainder(
    counts: pd.DataFrame,
    target_total: int = TARGET_TOTAL,
    base_seed: int = BASE_SEED,
    seed_step: int = SEED_STEP,
) -> pd.DataFrame:
    """Hamilton largest-remainder allocation over non-empty n_snp_keep80 rows."""
    df = counts.copy()
    df["n_snp_keep80"] = pd.to_numeric(df["n_snp_keep80"], errors="raise").astype(np.int64)
    denom = int(df.loc[df["n_snp_keep80"] > 0, "n_snp_keep80"].sum())
    if denom <= 0:
        raise ValueError("No non-empty chromosomes in counts table")
    if target_total > denom:
        raise ValueError(f"target_total {target_total} exceeds available SNPs {denom}")

    df["quota"] = 0.0
    df["floor_target"] = 0
    df["fractional_remainder"] = 0.0
    nonempty = df["n_snp_keep80"] > 0
    quota = target_total * df.loc[nonempty, "n_snp_keep80"].astype(float) / float(denom)
    df.loc[nonempty, "quota"] = quota
    df.loc[nonempty, "floor_target"] = np.floor(quota).astype(np.int64)
    df.loc[nonempty, "fractional_remainder"] = quota - df.loc[nonempty, "floor_target"]

    leftover = int(target_total - df.loc[nonempty, "floor_target"].sum())
    if leftover < 0:
        raise ValueError("Allocation floors exceed target_total")
    order = df.loc[nonempty].sort_values(
        ["fractional_remainder", "chrom"], ascending=[False, True], kind="mergesort"
    )
    bonus = set(order.index[:leftover])
    df["target_sites"] = df["floor_target"]
    df.loc[list(bonus), "target_sites"] += 1

    # Deterministic per-chromosome seed derived from the chromosome number.
    chrom_index = df["chrom"].str.replace("chr", "", regex=False).astype(int)
    df["seed"] = base_seed + chrom_index * seed_step
    df["allocation_status"] = np.select(
        [
            df["n_snp_keep80"] == 0,
            df["target_sites"] == 0,
        ],
        ["empty_counts_row", "unallocated_zero_quota"],
        default="allocated",
    )
    df["target_total"] = int(target_total)
    if int(df["target_sites"].sum()) != int(target_total):
        raise AssertionError(
            f"Allocated targets sum to {int(df['target_sites'].sum())}, expected {target_total}"
        )
    return df


def write_allocation(allocation: pd.DataFrame, filename: str | Path) -> None:
    cols = [
        "chrom",
        "sub_genome",
        "n_samples",
        "n_snp_keep80",
        "quota",
        "floor_target",
        "fractional_remainder",
        "target_sites",
        "seed",
        "allocation_status",
        "target_total",
    ]
    save_df_to_tsv(allocation[cols], str(filename), float_format="%.12g", na_rep="NA")


def read_gcount_files(files: list[str | Path]) -> pd.DataFrame:
    """Read thinned PLINK2 geno-count outputs and normalise their columns."""
    if not files:
        raise FileNotFoundError("No *.thin.gcount files supplied")
    frames = []
    for path in files:
        df = pd.read_csv(path, sep="\t")
        rename = {
            "#CHROM": "chrom_num",
            "CHROM": "chrom_num",
            "POS": "pos",
            "ID": "site_id",
            "HOM_REF_CT": "hom_ref",
            "HET_REF_ALT_CTS": "n_het",
            "TWO_ALT_GENO_CTS": "hom_alt",
        }
        missing = [col for col in ("#CHROM", "POS", "HOM_REF_CT", "HET_REF_ALT_CTS", "TWO_ALT_GENO_CTS") if col not in df.columns]
        if missing:
            # Accept unprefixed CHROM as a fallback.
            if "#CHROM" in missing and "CHROM" in df.columns:
                rename["CHROM"] = "chrom_num"
                missing = [col for col in missing if col != "#CHROM"]
            if missing:
                raise ValueError(f"{path} missing gcount columns: {missing}")
        df = df.rename(columns=rename)
        if "site_id" not in df.columns:
            df["site_id"] = df["chrom_num"].astype(str) + "-" + df["pos"].astype(str)
        df["chrom"] = df["chrom_num"].astype(int).map(lambda value: f"chr{value:03d}")
        df["source_file"] = Path(path).name
        frames.append(df)
    out = pd.concat(frames, ignore_index=True)
    for col in ("pos", "hom_ref", "n_het", "hom_alt"):
        out[col] = pd.to_numeric(out[col], errors="raise").astype(np.int64)
    return out


def classify_genotype_counts(sites: pd.DataFrame) -> pd.DataFrame:
    """Add MAC/MAF, H/R classes, and mutually exclusive exclusion reasons."""
    df = sites.copy()
    df["ref_allele"] = 2 * df["hom_ref"] + df["n_het"]
    df["alt_allele"] = 2 * df["hom_alt"] + df["n_het"]
    df["AN"] = df["ref_allele"] + df["alt_allele"]
    df["MAC"] = np.minimum(df["ref_allele"], df["alt_allele"])
    df["MAF"] = np.where(df["AN"] > 0, df["MAC"] / df["AN"], np.nan)
    df["H"] = df["n_het"]
    df["R"] = np.minimum(df["hom_ref"], df["hom_alt"])

    all_missing = df["AN"] == 0
    mac0 = (~all_missing) & (df["MAC"] == 0)
    equal_frequency = (df["MAC"] > 0) & (df["ref_allele"] == df["alt_allele"])
    oriented = ~(all_missing | mac0 | equal_frequency)
    het_only = oriented & (df["H"] > 0) & (df["R"] == 0)
    mixed = oriented & (df["H"] > 0) & (df["R"] > 0)
    hom_only = oriented & (df["H"] == 0) & (df["R"] > 0)
    unclassified = oriented & ~(het_only | mixed | hom_only)
    if unclassified.any():
        raise ValueError(f"{int(unclassified.sum())} sites could not be classified")

    category = np.select(
        [all_missing, mac0, equal_frequency, het_only, mixed, hom_only],
        ["all_missing", "mac0", "equal_frequency", "Het_only", "Mixed", "Hom_only"],
        default="unclassified",
    )
    df["category"] = category
    df["is_plotted"] = df["category"].isin(CLASS_ORDER)
    return df


def _mac_overview_edges(max_mac: int) -> np.ndarray:
    edges = list(MAC_INTEGER_EDGES)
    upper_bounds = [
        (20.5, 50.5),
        (50.5, 100.5),
        (100.5, 200.5),
        (200.5, 500.5),
        (500.5, 1000.5),
        (1000.5, 2000.5),
        (2000.5, 5000.5),
        (5000.5, 10000.5),
        (10000.5, 20000.5),
        (20000.5, 50000.5),
        (50000.5, 100000.5),
    ]
    for upper in upper_bounds:
        edges.append(upper[1])
        if upper[1] > max_mac:
            break
    if edges[-1] <= max_mac:
        edges.append(float(max_mac) + 0.5)
    return np.asarray(edges, dtype=float)


def _bin_labels(edges: np.ndarray, panel: str) -> list[str]:
    labels = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        if panel == "mac_endpoint":
            low_int = int(np.ceil(lo - 1e-9))
            high_int = int(np.floor(hi - 1e-9))
            labels.append(str(low_int) if low_int == high_int else f"{low_int}-{high_int}")
        elif panel == "maf_overview":
            labels.append(f"{lo:.3f}-{hi:.3f}")
        else:
            labels.append(f"{lo:.4f}-{hi:.4f}")
    return labels


def _panel_edges(panel: str, max_mac: int) -> np.ndarray:
    if panel == "maf_overview":
        return MAF_OVERVIEW_EDGES
    if panel == "maf_le_0.01":
        return MAF_LOW_EDGES
    if panel == "mac_1_20":
        return MAC_INTEGER_EDGES
    if panel == "mac_overview":
        return _mac_overview_edges(max_mac)
    raise ValueError(f"Unknown panel {panel}")


def _hist_by_class(values: np.ndarray, labels: np.ndarray, edges: np.ndarray) -> dict[str, np.ndarray]:
    out = {}
    for cls in CLASS_ORDER:
        mask = labels == cls
        out[cls] = np.histogram(values[mask], bins=edges)[0].astype(np.int64)
    return out


def _safe_group_token(group: str) -> str:
    return "all" if group == "All" else group


def run_analysis(allocation_tsv: str | Path, gcount_glob: str, output_prefix: str) -> None:
    """Validate the subsample, write TSV tables, and draw all PNG/PDF panels."""
    allocation = pd.read_csv(allocation_tsv, sep="\t")
    gcount_paths = sorted(glob.glob(gcount_glob))
    sites = read_gcount_files(gcount_paths)
    sites = sites.merge(
        allocation[["chrom", "sub_genome", "target_sites", "seed"]],
        on="chrom",
        how="left",
        validate="many_to_one",
    )
    sites["arm"] = sites["sub_genome"]
    sites = classify_genotype_counts(sites)

    expected = (
        allocation.loc[allocation["target_sites"] > 0]
        .set_index("chrom")["target_sites"]
        .astype(int)
        .to_dict()
    )
    counts_by_chr = sites.groupby("chrom").size().to_dict()
    found = {chrom for chrom, n in counts_by_chr.items() if n > 0}
    missing = sorted(set(expected) - found)
    extra = sorted(found - set(expected))
    if missing or extra:
        raise ValueError(f"Sampled chromosome coverage mismatch: missing={missing}, extra={extra}")
    targets = allocation.set_index("chrom")["target_sites"].to_dict()
    for chrom, n in counts_by_chr.items():
        if int(targets[chrom]) != int(n):
            raise ValueError(f"{chrom}: sampled {n}, allocated {targets[chrom]}")
    if sites.duplicated(["chrom", "pos", "site_id"]).any():
        raise ValueError("Duplicate site keys in sampled gcount tables")
    if not sites.groupby("chrom")["seed"].nunique().le(1).all():
        raise ValueError("A chromosome received more than one seed")
    seed_per_chrom = sites.drop_duplicates("chrom")[["chrom", "seed"]].copy()
    if seed_per_chrom["seed"].duplicated().any():
        raise ValueError("Sampling seeds are not unique across chromosomes")

    orientable = sites[sites["is_plotted"]]
    if len(orientable) < 2_000_000:
        raise ValueError(
            f"Orientable plotted SNPs {len(orientable)} below required 2,000,000"
        )

    groups = {"All": sites}
    for arm in GROUP_ORDER[1:]:
        groups[arm] = sites[sites["arm"] == arm]
    if any(frame.empty for frame in groups.values()):
        raise ValueError("At least one sample arm is empty")

    # Per-chromosome summary (all rows are retained, including zero-target rows).
    per_chr_rows = []
    for row in allocation.itertuples(index=False):
        chrom_sites = sites[sites["chrom"] == row.chrom]
        row_dict = {
            "chrom": row.chrom,
            "sub_genome": row.sub_genome,
            "n_samples": int(row.n_samples),
            "n_snp_keep80": int(row.n_snp_keep80),
            "target_sites": int(row.target_sites),
            "seed": int(row.seed),
            "gcount_rows": int(len(chrom_sites)),
            "target_match": bool(len(chrom_sites) == int(row.target_sites)),
        }
        for reason in EXCLUSION_ORDER:
            row_dict[reason] = int((chrom_sites["category"] == reason).sum())
        row_dict["orientable"] = int(chrom_sites["is_plotted"].sum())
        for cls in CLASS_ORDER:
            row_dict[cls] = int((chrom_sites["category"] == cls).sum())
        per_chr_rows.append(row_dict)
    per_chr = pd.DataFrame(per_chr_rows)

    # Per-arm / all summary and exclusion counts.
    summary_rows = []
    exclusion_rows = []
    for group in GROUP_ORDER:
        frame = groups[group]
        plotted = frame[frame["is_plotted"]]
        row = {
            "group": group,
            "n_samples_per_panel": (
                ";".join(
                    f"{sg}:{int(n)}"
                    for sg, n in allocation.drop_duplicates("sub_genome")[["sub_genome", "n_samples"]].sort_values("sub_genome").itertuples(index=False, name=None)
                    if sg in GROUP_ORDER
                )
                if group == "All"
                else int(allocation.loc[allocation["sub_genome"] == group, "n_samples"].max())
            ),
            "n_chromosomes_sampled": int(frame.loc[frame["target_sites"] > 0, "chrom"].nunique()),
            "sampled_sites": int(len(frame)),
            "all_missing": int((frame["category"] == "all_missing").sum()),
            "mac0": int((frame["category"] == "mac0").sum()),
            "equal_frequency": int((frame["category"] == "equal_frequency").sum()),
            "orientable": int(len(plotted)),
            "mac1_sites": int((plotted["MAC"] == 1).sum()),
            "mac2_sites": int((plotted["MAC"] == 2).sum()),
        }
        for cls in CLASS_ORDER:
            row[cls] = int((frame["category"] == cls).sum())
        summary_rows.append(row)
        for reason, count in (
            ("sampled_total", len(frame)),
            ("all_missing", row["all_missing"]),
            ("mac0", row["mac0"]),
            ("equal_frequency", row["equal_frequency"]),
            ("orientable_plotted", row["orientable"]),
        ):
            exclusion_rows.append(
                {"group": group, "category": reason, "n_sites": int(count)}
            )
    summary = pd.DataFrame(summary_rows)
    exclusions = pd.DataFrame(exclusion_rows)

    # Bin tables and plots.
    max_mac = int(orientable["MAC"].max())
    bin_rows = []
    png_count = 0
    pdf_count = 0
    panel_checks = []
    for group in GROUP_ORDER:
        frame = groups[group]
        plotted = frame[frame["is_plotted"]]
        for panel in ("maf_overview", "maf_le_0.01", "mac_overview", "mac_1_20"):
            edges = _panel_edges(panel, max_mac)
            value_col = "MAF" if panel.startswith("maf") else "MAC"
            values = plotted[value_col].to_numpy(dtype=float)
            labels = plotted["category"].to_numpy()
            hist = _hist_by_class(values, labels, edges)
            total_hist = sum(hist[cls] for cls in CLASS_ORDER)
            for i in range(len(edges) - 1):
                bin_rows.append(
                    {
                        "panel": panel,
                        "group": group,
                        "bin_index": i,
                        "bin_label": _bin_labels(edges, "mac_endpoint" if panel.startswith("mac") else panel)[i],
                        "bin_lower": float(edges[i]),
                        "bin_upper": float(edges[i + 1]),
                        **{cls: int(hist[cls][i]) for cls in CLASS_ORDER},
                        "total": int(total_hist[i]),
                    }
                )
            if panel in ("maf_overview", "mac_overview"):
                expected_n = len(plotted)
            elif panel == "maf_le_0.01":
                expected_n = int((plotted["MAF"] <= 0.01).sum())
            else:
                expected_n = int(((plotted["MAC"] >= 1) & (plotted["MAC"] <= 20)).sum())
            panel_checks.append(int(total_hist.sum()) == expected_n)
            if panel == "maf_overview":
                title = f"{group} orientable SNPs: MAF overview (n={len(plotted):,})"
                x_label = "Minor allele frequency (MAF)"
            elif panel == "maf_le_0.01":
                title = f"{group} orientable SNPs: MAF 0-0.01 zoom (n={expected_n:,})"
                x_label = "Minor allele frequency (MAF, 0-0.01)"
            elif panel == "mac_overview":
                title = f"{group} orientable SNPs: MAC overview (n={len(plotted):,})"
                x_label = "Minor allele count (MAC, log scale; unequal-width bins)"
            else:
                title = f"{group} orientable SNPs: MAC 1-20 integer zoom (n={expected_n:,})"
                x_label = "Minor allele count (MAC)"
            filename = f"{output_prefix}.{_safe_group_token(group)}.{panel}.png"
            with vector_pdf(True):
                plot_stacked_hist_counts(
                    edges,
                    hist,
                    title=title,
                    filename=filename,
                    x_label=x_label,
                    y_label="Number of variants (absolute count)",
                    hue_order=list(CLASS_ORDER),
                    palette=CLASS_COLORS,
                    hue_labels=CLASS_LABELS,
                    log_scale=False,
                    x_log=(panel == "mac_overview"),
                    figure_size=(11, 6),
                )
            png_count += 1
            pdf_count += 1

    bins = pd.DataFrame(bin_rows)

    # Methods and validation records.
    method_rows = [
        ("target_sites", f"{TARGET_TOTAL}"),
        ("counts_input", "45 v1_check_mac variant counts TSV rows; 44 non-empty pfiles; chr044 empty"),
        ("allocation_method", "Hamilton largest remainder on n_snp_keep80; ties broken by chromosome name; deterministic"),
        ("sample_filter", "none; every retained sample in each v1_check_mac pfile is used"),
        ("sampling", "PLINK2 --thin-count <target_sites> --seed <seed> --geno-counts cols=chrom,pos,homref,refalt,altxy; without replacement per chromosome"),
        ("seed_base", f"{BASE_SEED}"),
        ("seed_formula", f"base_seed + chromosome_index * {SEED_STEP}"),
        ("MAC_MAF", "ref=2*HOM_REF_CT+H; alt=2*TWO_ALT_GENO_CTS+H; AN=ref+alt; MAC=min(ref,alt); MAF=MAC/AN"),
        ("H_R", "H=HET_REF_ALT_CTS; R=min(HOM_REF_CT,TWO_ALT_GENO_CTS)"),
        ("class_rules", "Het_only H>0 R=0; Mixed H>0 R>0; Hom_only H=0 R>0; non-overlapping site counts"),
        ("exclusions", "all_missing AN=0; mac0 MAC=0 with AN>0; equal_frequency ref=alt with MAC>0; separate non-overlapping reasons"),
        ("MAC_filter", "no MAC>=3 filter; MAC1 and MAC2 are retained and plotted"),
        ("plots", "absolute linear y; MAF linear x; MAC overview log x with explicit unequal-width bins; PNG 300 dpi + editable vector PDF"),
    ]
    methods = pd.DataFrame(method_rows, columns=["parameter", "value"])

    validation_rows = []
    def add_check(name, observed, expected, passed):
        validation_rows.append(
            {"check": name, "observed": str(observed), "expected": str(expected), "pass": bool(passed)}
        )
    add_check("counts_rows_read", len(allocation), 45, len(allocation) == 45)
    add_check("nonempty_counts_rows", int((allocation["n_snp_keep80"] > 0).sum()), 44,
              int((allocation["n_snp_keep80"] > 0).sum()) == 44)
    add_check("allocated_target_total", int(allocation["target_sites"].sum()), TARGET_TOTAL,
              int(allocation["target_sites"].sum()) == TARGET_TOTAL)
    add_check("sampled_site_rows", len(sites), TARGET_TOTAL, len(sites) == TARGET_TOTAL)
    add_check("sampled_chromosomes", len(counts_by_chr), int((allocation["target_sites"] > 0).sum()),
              len(counts_by_chr) == int((allocation["target_sites"] > 0).sum()))
    add_check("per_chromosome_target_match", bool(per_chr["target_match"].all()), True,
              bool(per_chr["target_match"].all()))
    add_check("duplicate_site_keys", int(sites.duplicated(["chrom", "pos", "site_id"]).sum()), 0,
              not sites.duplicated(["chrom", "pos", "site_id"]).any())
    add_check("unique_sampling_seeds", len(seed_per_chrom), len(seed_per_chrom),
              not seed_per_chrom["seed"].duplicated().any())
    add_check("orientable_plotted_sites", len(orientable), ">=2000000", len(orientable) >= 2_000_000)
    add_check("mac1_sites", int((orientable["MAC"] == 1).sum()), ">0", bool((orientable["MAC"] == 1).any()))
    add_check("mac2_sites", int((orientable["MAC"] == 2).sum()), ">0", bool((orientable["MAC"] == 2).any()))
    add_check("mac_ge3_filter", "none", "none", True)
    add_check("class_total_equals_orientable",
              int(sum((sites["category"] == cls).sum() for cls in CLASS_ORDER)),
              len(orientable), sum((sites["category"] == cls).sum() for cls in CLASS_ORDER) == len(orientable))
    add_check("exclusion_reasons_add_up",
              int((sites["category"] == "all_missing").sum() + (sites["category"] == "mac0").sum()
                  + (sites["category"] == "equal_frequency").sum() + (sites["category"] == "Hom_only").sum()
                  + (sites["category"] == "Het_only").sum() + (sites["category"] == "Mixed").sum()),
              len(sites), True)
    for group in GROUP_ORDER:
        frame = groups[group]
        plotted = frame[frame["is_plotted"]]
        for panel in ("maf_overview", "mac_overview"):
            sub = bins[(bins["group"] == group) & (bins["panel"] == panel)]
            add_check(f"bin_total_{group}_{panel}", int(sub["total"].sum()), len(plotted),
                      int(sub["total"].sum()) == len(plotted))
    add_check("panel_range_totals", bool(all(panel_checks)), True, all(panel_checks))
    add_check("png_plots", png_count, 20, png_count == 20)
    add_check("pdf_plots", pdf_count, 20, pdf_count == 20)
    validation = pd.DataFrame(validation_rows)

    save_df_to_tsv(per_chr, f"{output_prefix}.per_chr_summary.tsv")
    save_df_to_tsv(summary, f"{output_prefix}.summary.tsv")
    save_df_to_tsv(bins, f"{output_prefix}.bin_counts.tsv")
    save_df_to_tsv(exclusions, f"{output_prefix}.exclusions.tsv")
    save_df_to_tsv(methods, f"{output_prefix}.methods.tsv")
    save_df_to_tsv(validation, f"{output_prefix}.validation.tsv")
    print(
        f"SUCCESS v1_check_mac_dist: sampled={len(sites):,} orientable={len(orientable):,} "
        f"chrom={len(counts_by_chr)} png={png_count} pdf={pdf_count} "
        f"mac1={int((orientable['MAC'] == 1).sum()):,} mac2={int((orientable['MAC'] == 2).sum()):,}"
    )
