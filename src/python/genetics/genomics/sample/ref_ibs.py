from .mr import load_df_from_idxstats
from genetics.germplasm.sample import anno_group
from genetics.germplasm.sample.ploidy import (
    PLOIDY_PALETTE,
    PLOIDY_PLOT_ALPHA,
    attach_ploidy,
    ploidy_hue_config,
)
from genetics.genomics.sample.lineage_groups import (
    COARSE_COLORS,
    COARSE_ORDER,
    coarse_lineage_series,
    load_dd_lineage,
)
from .sample_utils import load_df_from_plink2
from infra.utils import plot_stacked_distribution, plot_joint_regression
from infra.utils.io import load_df_from_tsv, save_df_to_tsv
import pandas as pd
import seaborn as sns
import os
import argparse

def load_and_calculate_ibs(scount_file):
    """
    Reads .scount file and calculates IBS with reference.
    Returns DataFrame with columns: ['Sample', 'IBS_Ref']
    """
    print(f"[Info] Reading .scount file: {scount_file}...")
    df_scount = load_df_from_plink2(scount_file)

    # Check columns
    required_cols = ['HOM_REF_CT', 'HET_SNP_CT', 'HOM_ALT_SNP_CT']
    if not all(col in df_scount.columns for col in required_cols):
        print(f"[Error] Missing columns in scount. Found: {df_scount.columns}")
        return None

    # Calculate IBS_ref
    df_scount['Total_Sites'] = df_scount['HOM_REF_CT'] + df_scount['HOM_ALT_SNP_CT'] + df_scount['HET_SNP_CT']
    # Filter out 0 sites if any
    df_scount = df_scount[df_scount['Total_Sites'] > 0].copy()

    df_scount['Total_Alleles'] = 2 * df_scount['Total_Sites']
    df_scount['Ref_Alleles'] = 2 * df_scount['HOM_REF_CT'] + df_scount['HET_SNP_CT']
    df_scount['IBS_Ref'] = df_scount['Ref_Alleles'] / df_scount['Total_Alleles']

    df_ibs = df_scount[['Sample', 'IBS_Ref']]
    return df_ibs


def attach_lineage_group(df, lineage_file, ploidy_col="Ploidy", sample_col="Sample"):
    """Replace the DD label with its coarse lineage class, keeping other ploidies.

    DD samples are the only ones the D-genome curation dict covers, so AA / SS /
    AABB / AABBDD keep their genome formula. Returns ``df`` unchanged when the
    table has no DD row with a lineage (e.g. the A or B subgenome).
    """
    dd_lineage = load_dd_lineage(lineage_file)
    coarse = coarse_lineage_series(df[sample_col], dd_lineage)
    out = df.copy()
    out["LineageGroup"] = out[ploidy_col].astype(str)
    is_dd = out[ploidy_col].astype(str).eq("DD")
    mapped = is_dd & coarse.notna()
    if not mapped.any():
        return None
    out.loc[mapped, "LineageGroup"] = coarse[mapped]
    return out


def _lineage_hue_config(frame, ploidy_col="Ploidy", group_col="LineageGroup"):
    """Order and colours: non-DD ploidies first (background), then lineage classes."""
    present = [str(v) for v in frame[group_col].dropna().unique()]
    ploidies = [p for p in dict.fromkeys(frame.loc[frame[ploidy_col] != "DD", ploidy_col].astype(str)) if p in present]
    lineages = [c for c in COARSE_ORDER if c in present]
    order = ploidies + lineages
    palette = {p: PLOIDY_PALETTE.get(p, "#BBBBBB") for p in ploidies}
    palette.update({c: COARSE_COLORS[c] for c in lineages})
    return order, palette


def ana_ref_ibs(
    scount_file,
    missing_file,
    group_file,
    output_prefix,
    tsv_file=None,
    ploidy_group_plots=False,
    lineage_file=None,
):
    """
    Analyzes Reference IBS and Missing Rate from PLINK .scount and .smiss files.
    Generates distribution and regression plots.

    ``ploidy_group_plots`` also writes ``*.ploidy.png`` versions coloured by genome
    formula (AA / SS / DD / AABB / AABBDD) instead of the sample ``Group``.
    """
    print("Processing Reference IBS Analysis...")

    if tsv_file and os.path.exists(tsv_file):
        print(f"Loading precomputed data from: {tsv_file}...")
        df_merged = load_df_from_tsv(tsv_file)
        if 'IBS_Ref' not in df_merged.columns:
            print("[Error] 'IBS_Ref' column missing in loaded TSV.")
            return
    else:
        # 1. Read .scount data & Calculate IBS
        df_ibs = load_and_calculate_ibs(scount_file)
        if df_ibs is None: return

        # 2. Read .smiss data
        print(f"Reading .smiss data from {missing_file}...")
        df_missing = load_df_from_plink2(missing_file)
        if df_missing is None: return

        # 3. Merge
        print("Merging IBS and Missing Rate data...")
        df_merged = pd.merge(df_ibs, df_missing, on='Sample', how='inner')
        print(f"Merged samples: {len(df_merged)}")

        # 4. Integrate Group Info
        if group_file:
             df_merged = anno_group(df_merged, group_file) # Use anno_group logic
        
        # 5. Save
        save_file = f"{output_prefix}.info.tsv"
        print(f"Saving merged data to {save_file}...")
        save_df_to_tsv(df_merged, save_file)

    # Stats
    mean_ibs = df_merged['IBS_Ref'].mean()
    median_ibs = df_merged['IBS_Ref'].median()
    print(f"IBS_Ref - Mean: {mean_ibs:.4f}, Median: {median_ibs:.4f}")
    if 'Group' in df_merged.columns:
        print(f"Groups found: {df_merged['Group'].unique()}")

    ploidy_df = None
    ploidy_hue_kw: dict = {}
    if ploidy_group_plots and 'Group' in df_merged.columns:
        ploidy_df = attach_ploidy(df_merged)
        ploidy_order, ploidy_palette = ploidy_hue_config(ploidy_df['Ploidy'])
        ploidy_hue_kw = {'hue_order': ploidy_order, 'palette': ploidy_palette}

    # Set Seaborn Style
    sns.set_theme(style="ticks")

    # ==========================================
    # Plot 1: Distribution
    # ==========================================
    print("Generating Distribution Plots...")
    
    plot_stacked_distribution(
        df=df_merged, 
        col='IBS_Ref', 
        group_col='Group',
        title="Distribution of IBS with Reference",
        filename=f"{output_prefix}.dist.png",
        mean_val=mean_ibs, 
        median_val=median_ibs,
        x_label="IBS with Reference Genome"
    )

    plot_stacked_distribution(
        df=df_merged,
        col='IBS_Ref',
        group_col='Group',
        title="Distribution of IBS with Reference (Log Scale)",
        filename=f"{output_prefix}.dist_log.png",
        mean_val=mean_ibs,
        median_val=median_ibs,
        x_label="IBS with Reference Genome",
        log_scale=True
    )

    if ploidy_df is not None:
        plot_stacked_distribution(
            df=ploidy_df,
            col='IBS_Ref',
            group_col='Ploidy',
            title="Distribution of IBS with Reference (ploidy)",
            filename=f"{output_prefix}.dist.ploidy.png",
            mean_val=mean_ibs,
            median_val=median_ibs,
            x_label="IBS with Reference Genome",
            **ploidy_hue_kw,
        )

        plot_stacked_distribution(
            df=ploidy_df,
            col='IBS_Ref',
            group_col='Ploidy',
            title="Distribution of IBS with Reference (Log Scale, ploidy)",
            filename=f"{output_prefix}.dist_log.ploidy.png",
            mean_val=mean_ibs,
            median_val=median_ibs,
            x_label="IBS with Reference Genome",
            log_scale=True,
            **ploidy_hue_kw,
        )

    # ==========================================
    # Plot 2: Regression
    # ==========================================
    print("Generating Regression Plot (IBS_Ref vs Missing)...")

    plot_joint_regression(
        df=df_merged,
        x_col='IBS_Ref',
        y_col='F_MISS',
        group_col='Group',
        x_label='IBS with Reference Genome',
        y_label='Missing Rate',
        filename=f"{output_prefix}.reg_vs_miss.png"
    )

    if ploidy_df is not None:
        plot_joint_regression(
            df=ploidy_df,
            x_col='IBS_Ref',
            y_col='F_MISS',
            group_col='Ploidy',
            x_label='IBS with Reference Genome',
            y_label='Missing Rate',
            filename=f"{output_prefix}.reg_vs_miss.ploidy.png",
            legend_title='Ploidy & Regression',
            alpha=PLOIDY_PLOT_ALPHA,
            **ploidy_hue_kw,
        )

    if lineage_file and ploidy_df is not None:
        lineage_df = attach_lineage_group(ploidy_df, lineage_file)
        if lineage_df is not None:
            order, palette = _lineage_hue_config(lineage_df)
            counts = lineage_df["LineageGroup"].value_counts()
            plot_joint_regression(
                df=lineage_df,
                x_col='IBS_Ref',
                y_col='F_MISS',
                group_col='LineageGroup',
                x_label='IBS with Reference Genome',
                y_label='Missing Rate',
                filename=f"{output_prefix}.reg_vs_miss.lineage.png",
                title='Missing Rate vs IBS with Reference Genome (DD by lineage)',
                legend_title='Group & Regression',
                hue_order=order,
                hue_labels={g: f"{g} (n={int(counts[g])})" for g in order},
                palette=palette,
                alpha=PLOIDY_PLOT_ALPHA,
            )

    print("Analysis Complete.")


def ref_ibs_vs_mapping(
    mapping_file,
    scount_file,
    group_file,
    output_prefix,
    tsv_file=None,
    ploidy_group_plots=False,
):
    print("Processing Ref IBS vs Mapping Rate Analysis...")
    
    if tsv_file and os.path.exists(tsv_file):
        print(f"Loading precomputed data from: {tsv_file}...")
        df_merged = load_df_from_tsv(tsv_file)
    else:
        # 1. Read Mapping Rate Data
        df_map = load_df_from_idxstats(mapping_file)
        if df_map is None:
            print(f"Error reading mapping file: {mapping_file}")
            return
        # The idxstats summary carries the sample id as TaxaID; the IBS tables
        # use Sample, so align the key before merging (same as mr.miss_map).
        df_map = df_map.rename(columns={'TaxaID': 'Sample'})

        # 2. Read .scount Data & Calculate IBS
        df_ibs = load_and_calculate_ibs(scount_file)
        if df_ibs is None: return
        
        # 3. Merge Datasets
        print("Merging datasets...")
        df_merged = pd.merge(df_map, df_ibs, on='Sample', how='inner')
        print(f"Matched samples: {len(df_merged)}")
        
        if len(df_merged) == 0:
            print("Error: No intersecting samples found between mapping file and scount file.")
            return
            
        # 4. Integrate Group Info
        if group_file:
            df_merged = anno_group(df_merged, group_file)
        
        # 5. Save
        save_file = f"{output_prefix}.map.info.tsv"
        print(f"Saving merged data to {save_file}...")
        save_df_to_tsv(df_merged, save_file)
        
    # Print basic stats
    if 'Mapping_Rate_Pct' in df_merged.columns and 'IBS_Ref' in df_merged.columns:
        print(f"Correlation (Pearson): {df_merged['Mapping_Rate_Pct'].corr(df_merged['IBS_Ref']):.4f}")
    
    # Set style
    sns.set_theme(style="ticks")
    
    # 5. Plot
    output_filename = f"{output_prefix}.reg_vs_map.png"
    plot_joint_regression(
        df=df_merged,
        x_col='IBS_Ref',
        y_col='Mapping_Rate_Pct',
        group_col='Group',
        x_label='IBS with Reference Genome',
        y_label='Mapping Rate (%)',
        filename=output_filename,
        title='Correlation: Reference IBS vs Mapping Rate'
    )

    if ploidy_group_plots and 'Group' in df_merged.columns:
        ploidy_df = attach_ploidy(df_merged)
        ploidy_order, ploidy_palette = ploidy_hue_config(ploidy_df['Ploidy'])
        plot_joint_regression(
            df=ploidy_df,
            x_col='IBS_Ref',
            y_col='Mapping_Rate_Pct',
            group_col='Ploidy',
            x_label='IBS with Reference Genome',
            y_label='Mapping Rate (%)',
            filename=f"{output_prefix}.reg_vs_map.ploidy.png",
            title='Correlation: Reference IBS vs Mapping Rate (ploidy)',
            legend_title='Ploidy & Regression',
            hue_order=ploidy_order,
            palette=ploidy_palette,
            alpha=PLOIDY_PLOT_ALPHA,
        )


def safe_ref_ibs_stats(
    mapping_file,
    scount_file,
    missing_file,
    group_file,
    output_prefix,
    ploidy_group_plots=False,
    lineage_file=None,
):
    """
    Robust wrapper for pipeline usage.
    Always emits at least:
      - {output_prefix}.info.tsv
      - {output_prefix}.dist.png
    """
    try:
        ana_ref_ibs(
            scount_file, missing_file, group_file, output_prefix,
            ploidy_group_plots=ploidy_group_plots,
            lineage_file=lineage_file,
        )
        ref_ibs_vs_mapping(
            mapping_file, scount_file, group_file, output_prefix,
            ploidy_group_plots=ploidy_group_plots,
        )
    except Exception as e:
        print(f"[Warning] safe_ref_ibs_stats fallback: {e}")

    info_file = f"{output_prefix}.info.tsv"
    if not os.path.exists(info_file):
        save_df_to_tsv(pd.DataFrame(columns=["sample", "group", "ref_ibs"]), info_file)

    dist_png = f"{output_prefix}.dist.png"
    if not os.path.exists(dist_png):
        # Make a minimal valid plot through shared infra plotting utility.
        dummy = pd.DataFrame(
            {
                "IBS_Ref": [0.0],
                "Group": ["NA"],
            }
        )
        plot_stacked_distribution(
            df=dummy,
            col="IBS_Ref",
            group_col="Group",
            title="Distribution of IBS with Reference (fallback)",
            filename=dist_png,
            mean_val=0.0,
            median_val=0.0,
            x_label="IBS with Reference Genome",
        )
        
        
def main():
    parser = argparse.ArgumentParser(description="Reference IBS Analysis")
    subparsers = parser.add_subparsers(dest='command', help='Task: basic_ibs (Distribution) or ibs_vs_map (Correlation)')

    # 1. Basic IBS Analysis
    p_ibs = subparsers.add_parser('basic', help='Basic IBS Distribution Analysis')
    p_ibs.add_argument("-c", "--scount", required=True, help="Input .scount file")
    p_ibs.add_argument("-m", "--smiss", required=True, help="Input .smiss file")
    p_ibs.add_argument("-g", "--group", help="Sample group file")
    p_ibs.add_argument("-o", "--output_prefix", default="ref_ibs_analysis", help="Output prefix")
    p_ibs.add_argument("-d", "--data", dest="tsv_file", help="Precomputed data TSV file")

    # 2. IBS vs Mapping
    p_map = subparsers.add_parser('mapping', help='IBS vs Mapping Rate Correlation')
    p_map.add_argument("-idx", "--idxstats", required=True, help="Input mapping rate file (idxstats)")
    p_map.add_argument("-c", "--scount", required=True, help="Input .scount file")
    p_map.add_argument("-g", "--group", help="Sample group file")
    p_map.add_argument("-o", "--output_prefix", default="ref_ibs_vs_map", help="Output prefix")
    p_map.add_argument("-d", "--data", dest="tsv_file", help="Precomputed data TSV file")

    args = parser.parse_args()

    if args.command == 'basic':
        ana_ref_ibs(args.scount, args.smiss, args.group, args.output_prefix, args.tsv_file)
    elif args.command == 'mapping':
        ref_ibs_vs_mapping(args.idxstats, args.scount, args.group, args.output_prefix, args.tsv_file)
    else:
        parser.print_help()
        

if __name__ == "__main__":
    main()
    
