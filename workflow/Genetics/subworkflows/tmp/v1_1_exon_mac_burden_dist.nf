#!/usr/bin/env nextflow
/*
 * WAP v1_1_exon coding-mask MAC filters and gene-level burden genotype changes.
 *
 * LoF = coding_mask plof_high; protein-altering = non-LoF protein_altering.
 * For every MAC >= 3, 4, ..., 100, count retained sites and compare per-gene x
 * per-sample COUNT dosage and carrier states with the unfiltered baseline.
 * Outputs PNG plots only (no PDF) under a new stats/v1_1_exon/mac_burden_dist
 * directory.  No existing v1_1_exon outputs are modified.
 *
 * Launch from /data/home/tusr1/01projects/vmap4/20stats.genome/71run_v1_1_exon_mac_burden_dist:
 *   nextflow run /data/home/tusr1/git/script/workflow/Genetics/subworkflows/tmp/v1_1_exon_mac_burden_dist.nf \
 *     -c /data/home/tusr1/git/script/workflow/Genetics/nextflow.config \
 *     --home_dir /data/home/tusr1/01projects/vmap4 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod v1_1_exon
 */
nextflow.enable.dsl=2

params.v1_1_exon_mac_burden_tag = "v1_1_exon_mac_burden"

process mac_burden_arm {
    tag "${arm} coding-mask MAC burden"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '24 GB'
    maxForks 3
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/mac_burden_dist/logs", mode: 'copy', overwrite: false, pattern: "v1_1_exon_mac_burden.*.log"

    input:
    tuple val(arm), path(bed), path(bim), path(fam), path(keep), path(audit), path(variant_sets)

    output:
    path("v1_1_exon_mac_burden.${arm}.*.tsv"), emit: tables
    path("v1_1_exon_mac_burden.${arm}.log"), emit: logs

    script:
    """
    set -euo pipefail
    export NUMBA_CACHE_DIR="\$PWD/.numba_cache" MPLCONFIGDIR="\$PWD/.mplconfig"
    mkdir -p "\$NUMBA_CACHE_DIR" "\$MPLCONFIGDIR"
    python - <<'PY' > "v1_1_exon_mac_burden.${arm}.log" 2>&1
    from genetics.genomics.variant.v1_1_exon_mac_burden import run_arm
    run_arm(
        arm="${arm}",
        bed_path="${bed}",
        bim_path="${bim}",
        fam_path="${fam}",
        keep_path="${keep}",
        audit_path="${audit}",
        variant_sets_path="${variant_sets}",
        out_dir=".",
    )
    PY
    """
}

process mac_burden_aggregate {
    tag "v1_1_exon MAC burden aggregate and PNG plots"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '8 GB'
    maxForks 1
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/mac_burden_dist/info", mode: 'copy', overwrite: false, pattern: "*.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/mac_burden_dist/plots", mode: 'copy', overwrite: false, pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/mac_burden_dist/logs", mode: 'copy', overwrite: false, pattern: "*.log"

    input:
    path arm_tables, stageAs: 'inputs/*'

    output:
    path("v1_1_exon_mac_burden.site_counts_by_threshold.tsv"), emit: site_counts
    path("v1_1_exon_mac_burden.burden_change_summary.tsv"), emit: burden_change
    path("v1_1_exon_mac_burden.mac_histogram.tsv"), emit: mac_histogram
    path("v1_1_exon_mac_burden.mac_distribution_bins.tsv"), emit: mac_bins
    path("v1_1_exon_mac_burden.methods.tsv"), emit: methods
    path("v1_1_exon_mac_burden.validation.tsv"), emit: validation
    path("v1_1_exon_mac_burden.mac_distribution_overview.png"), emit: mac_distribution_overview
    path("v1_1_exon_mac_burden.mac_distribution_0_100.png"), emit: mac_distribution_0_100
    path("v1_1_exon_mac_burden.site_retention.png"), emit: site_retention
    path("v1_1_exon_mac_burden.burden_change.png"), emit: burden_change_plot
    path("v1_1_exon_mac_burden.aggregate.log"), emit: logs

    script:
    """
    set -euo pipefail
    export NUMBA_CACHE_DIR="\$PWD/.numba_cache" MPLCONFIGDIR="\$PWD/.mplconfig"
    mkdir -p "\$NUMBA_CACHE_DIR" "\$MPLCONFIGDIR"
    python - <<'PY' > v1_1_exon_mac_burden.aggregate.log 2>&1
    from genetics.genomics.variant.v1_1_exon_mac_burden import run_aggregate
    run_aggregate("inputs/*.tsv", ".")
    PY
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'v1_1_exon_mac_burden_dist: --output_dir, --job, and --mod are required.'
    }
    if (params.mod != 'v1_1_exon') {
        error 'v1_1_exon_mac_burden_dist: --mod must be v1_1_exon'
    }
    def base = "${params.output_dir}/${params.job}/process/v1_1_exon"
    def info = "${params.output_dir}/${params.job}/stats/${params.mod}/info"
    def arms = ["A", "B", "D"]
    def tasks = Channel.fromList(arms).map { arm ->
        tuple(
            arm,
            file("${base}/analysis_input/${arm}.analysis.bed", checkIfExists: true),
            file("${base}/analysis_input/${arm}.analysis.bim", checkIfExists: true),
            file("${base}/analysis_input/${arm}.analysis.fam", checkIfExists: true),
            file("${base}/sample/assoc.common.keep", checkIfExists: true),
            file("${base}/analysis_input/${arm}.bed.audit.tsv", checkIfExists: true),
            file("${info}/${arm}.variant_sets.tsv", checkIfExists: true),
        )
    }
    mac_burden_arm(tasks)
    mac_burden_aggregate(mac_burden_arm.out.tables.collect())
}
