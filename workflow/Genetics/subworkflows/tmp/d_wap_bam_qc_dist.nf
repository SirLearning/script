#!/usr/bin/env nextflow
/*
 * Retired. stats/bam_qc_dist and stats/bam_qc_dist_wg were removed 2026-12-02.
 * The published BAM QC figures are the lineage stacks from
 * d_lineage_bam_qc_stack.nf under stats/bam_qc_lineage.
 * genetics.genomics.sample.bam_qc_dist remains as a library for metric
 * transforms used by bam_qc_lineage_stack.
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'bam_qc_dist'
params.metrics = null
params.multiregion = null
params.plot_prefix = 'bam_qc'
params.scope_label = ''
params.run_tag = '1'

process plot_d_wap_bam_qc {
    tag "D/WAP BAM QC distributions"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '4.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', pattern: "*.png"

    input:
    tuple path(metrics), path(multiregion)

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

    from genetics.genomics.sample.bam_qc_dist import run_bam_qc_dist

    run_bam_qc_dist(
        "${metrics}",
        "${multiregion}",
        ".",
        prefix="${params.plot_prefix}",
        scope_label="${params.scope_label}",
    )
    """
}

workflow {
    error 'd_wap_bam_qc_dist is retired. stats/bam_qc_dist and stats/bam_qc_dist_wg were removed. Use d_lineage_bam_qc_stack.nf (--mod bam_qc_lineage).'
}
