#!/usr/bin/env nextflow
/*
 * Full-sample v1_1_exon coding-mask MAC filters and WAP gene burden changes.
 *
 * MAC is computed across all samples in each arm's full v1_1_exon pfile
 * (A/B 5,470, D 5,270), while the burden genotype matrix is the 1,993-sample
 * WAP common BED.  LoF = coding_mask plof_high; protein-altering = non-LoF
 * protein_altering.  For every MAC >= 3, 4, ..., 100, count retained sites and
 * compare per-gene x per-sample COUNT/carrier states with the unfiltered
 * baseline.  PNG outputs only (no PDF) under a new stats/v1_1_exon/
 * mac_burden_dist_all_samples directory; no existing outputs are modified.
 *
 * Launch from a new 20stats.genome/72run_v1_1_exon_mac_burden_dist_all_samples.
 */
nextflow.enable.dsl=2

params.v1_1_exon_mac_burden_full_tag = "v1_1_exon_mac_burden_full"

process mac_burden_full_arm {
    tag "${arm} full-sample MAC burden"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '32 GB'
    maxForks 3
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/mac_burden_dist_all_samples/logs", mode: 'copy', overwrite: false, pattern: "v1_1_exon_mac_burden_full.*.log"

    input:
    tuple val(arm), path(pgen), path(pvar), path(psam), path(bed), path(bim), path(fam), path(keep), path(audit), path(variant_sets)

    output:
    path("v1_1_exon_mac_burden_full.${arm}.*.tsv"), emit: tables
    path("v1_1_exon_mac_burden_full.${arm}.log"), emit: logs

    script:
    """
    set -euo pipefail
    export NUMBA_CACHE_DIR="\$PWD/.numba_cache" MPLCONFIGDIR="\$PWD/.mplconfig"
    mkdir -p "\$NUMBA_CACHE_DIR" "\$MPLCONFIGDIR"
    python - <<'PY' > "v1_1_exon_mac_burden_full.${arm}.log" 2>&1
    from genetics.genomics.variant.v1_1_exon_mac_burden_full import run_arm_full
    run_arm_full(
        arm="${arm}",
        pgen_path="${pgen}",
        pvar_path="${pvar}",
        psam_path="${psam}",
        bed_path="${bed}",
        bim_path="${bim}",
        fam_path="${fam}",
        keep_path="${keep}",
        audit_path="${audit}",
        variant_sets_path="${variant_sets}",
        out_dir=".",
        threads=${task.cpus},
        memory_mb=22000,
    )
    PY
    """
}

process mac_burden_full_aggregate {
    tag "v1_1_exon full-sample MAC burden aggregate and PNG plots"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '8 GB'
    maxForks 1
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/mac_burden_dist_all_samples/info", mode: 'copy', overwrite: false, pattern: "*.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/mac_burden_dist_all_samples/plots", mode: 'copy', overwrite: false, pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/mac_burden_dist_all_samples/logs", mode: 'copy', overwrite: false, pattern: "*.log"

    input:
    path arm_tables, stageAs: 'inputs/*'

    output:
    path("v1_1_exon_mac_burden_full.site_counts_by_threshold.tsv"), emit: site_counts
    path("v1_1_exon_mac_burden_full.burden_change_summary.tsv"), emit: burden_change
    path("v1_1_exon_mac_burden_full.mac_histogram.tsv"), emit: mac_histogram
    path("v1_1_exon_mac_burden_full.mac_distribution_bins.tsv"), emit: mac_bins
    path("v1_1_exon_mac_burden_full.methods.tsv"), emit: methods
    path("v1_1_exon_mac_burden_full.validation.tsv"), emit: validation
    path("v1_1_exon_mac_burden_full.mac_distribution_overview.png"), emit: mac_distribution_overview
    path("v1_1_exon_mac_burden_full.mac_distribution_0_100.png"), emit: mac_distribution_0_100
    path("v1_1_exon_mac_burden_full.site_retention.png"), emit: site_retention
    path("v1_1_exon_mac_burden_full.burden_change.png"), emit: burden_change_plot
    path("v1_1_exon_mac_burden_full.aggregate.log"), emit: logs

    script:
    """
    set -euo pipefail
    export NUMBA_CACHE_DIR="\$PWD/.numba_cache" MPLCONFIGDIR="\$PWD/.mplconfig"
    mkdir -p "\$NUMBA_CACHE_DIR" "\$MPLCONFIGDIR"
    python - <<'PY' > v1_1_exon_mac_burden_full.aggregate.log 2>&1
    from genetics.genomics.variant.v1_1_exon_mac_burden_full import run_aggregate
    run_aggregate("inputs/*.tsv", ".")
    PY
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'v1_1_exon_mac_burden_full_dist: --output_dir, --job, and --mod are required.'
    }
    if (params.mod != 'v1_1_exon') {
        error 'v1_1_exon_mac_burden_full_dist: --mod must be v1_1_exon'
    }
    def base = "${params.output_dir}/${params.job}/process/v1_1_exon"
    def info = "${params.output_dir}/${params.job}/stats/${params.mod}/info"
    def arms = ["A", "B", "D"]
    def tasks = Channel.fromList(arms).map { arm ->
        tuple(
            arm,
            file("${base}/${arm}_test.plink2.pgen", checkIfExists: true),
            file("${base}/${arm}_test.plink2.pvar", checkIfExists: true),
            file("${base}/${arm}_test.plink2.psam", checkIfExists: true),
            file("${base}/analysis_input/${arm}.analysis.bed", checkIfExists: true),
            file("${base}/analysis_input/${arm}.analysis.bim", checkIfExists: true),
            file("${base}/analysis_input/${arm}.analysis.fam", checkIfExists: true),
            file("${base}/sample/assoc.common.keep", checkIfExists: true),
            file("${base}/analysis_input/${arm}.bed.audit.tsv", checkIfExists: true),
            file("${info}/${arm}.variant_sets.tsv", checkIfExists: true),
        )
    }
    mac_burden_full_arm(tasks)
    mac_burden_full_aggregate(mac_burden_full_arm.out.tables.collect())
}
