#!/usr/bin/env nextflow
/*
 * D BAM QC distributions stacked by dd_lineage.
 *
 * Live BAM QC figure entry. Cohort-level D-vs-WAP distributions
 * (stats/bam_qc_dist, stats/bam_qc_dist_wg) were removed 2026-12-02.
 * Every histogram bin is one stacked segment per lineage, through
 * genetics.genomics.sample.bam_qc_lineage_stack. One PNG per metric.
 * --lineage_level fine keeps dd_lineage as given; coarse collapses it into
 * L1 (L1/L1E/L1EX/L1EY/L1W), L1/L2, L2 (L2/L2E/L2W) and L3, plus a
 * new_download class for the D_0565-D_0601 batch.
 *
 * Publishes under {output_dir}/{job}/stats/{mod}/plots:
 *   <prefix>.mapped_fraction.stacked.png
 *   <prefix>.mapq30.stacked.png
 *   <prefix>.mismatch_rate.stacked.png
 *   <prefix>.mean_nm.stacked.png
 *   <prefix>.het.stacked.png
 *   <prefix>.called_sites.stacked.png
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/d_lineage_bam_qc_stack.nf \
 *     -c .../nextflow.config \
 *     --home_dir /data/home/tusr1/01projects/vmap4 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod bam_qc_lineage \
 *     --metrics <d_wap_metrics_lineage.tsv>
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'bam_qc_lineage'
params.metrics = null
params.plot_prefix = 'bam_qc_lineage'
params.cohort = 'D'
params.lineage_level = 'fine'
params.run_tag = '1'

process plot_d_lineage_bam_qc {
    tag "D BAM QC stacked by dd_lineage"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '4.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', pattern: "*.png"

    input:
    path(metrics)

    output:
    path("*.png"), emit: plots

    script:
    """
    #!/usr/bin/env python
    # run tag: ${params.run_tag}
    import logging
    import sys
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.sample.bam_qc_lineage_stack import run_bam_qc_lineage_stack

    run_bam_qc_lineage_stack(
        "${metrics}",
        ".",
        prefix="${params.plot_prefix}",
        cohort="${params.cohort}",
        level="${params.lineage_level}",
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'd_lineage_bam_qc_stack: --output_dir, --job, and --mod are required'
    }
    if (!params.metrics) {
        error 'd_lineage_bam_qc_stack: --metrics is required'
    }
    Channel.of(file(params.metrics)).set { metric_inputs }
    plot_d_lineage_bam_qc(metric_inputs)
}
