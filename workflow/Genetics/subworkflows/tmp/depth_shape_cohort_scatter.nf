#!/usr/bin/env nextflow
/*
 * Publish the cohort-wide depth-shape scatter (mean depth vs covered fraction).
 *
 * Reads a table with `sample, cohort, genome_mean, covered_fraction` columns — the
 * shape produced by screening every mosdepth summary, which needs no BAM access — and
 * writes one figure plus a copy of the table.
 *
 * Launch from a vmap4 run folder and log the command in doc/progress/YYYY-MM-DD.md
 * (#### NF replay). Example:
 *   nextflow run .../subworkflows/tmp/depth_shape_cohort_scatter.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job benchmark --mod popdep_bench \
 *     --cohort_table /data/home/tusr1/01projects/vmap4/18stats.genome/18run_.../near_depth_coverage.info.tsv
 */

nextflow.enable.dsl=2

params.job = 'benchmark'
params.mod = 'popdep_bench'
params.publish_subdir = 'near_depth_compare'
params.cohort_table = null
params.stem = 'cohort_depth_shape'
params.highlight = 'P0255'

process plot_cohort_depth_shape {
    tag "cohort depth shape ${params.stem}"

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    publishDir "${publish_base}/plots/${params.publish_subdir}", mode: 'copy', pattern: "*.png"
    publishDir "${publish_base}/info", mode: 'copy', pattern: "*.tsv"

    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '8.GB'
    errorStrategy 'terminate'

    input:
    path cohort_table

    output:
    path "*.png", emit: plots
    path "*.tsv", emit: info

    script:
    """
    #!/usr/bin/env python
    import sys

    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    import pandas as pd
    from genetics.genomics.variant.bam_site_depth import plot_cohort_depth_shape_scatter
    from infra.utils.io import save_df_to_tsv

    frame = pd.read_csv("${cohort_table}", sep="\\t")
    plot_cohort_depth_shape_scatter(
        frame,
        "${params.stem}.png",
        highlight="${params.highlight}",
    )
    plot_cohort_depth_shape_scatter(
        frame,
        "${params.stem}.zoom.png",
        highlight="${params.highlight}",
        x_lim=(0.0, 1.5),
        title_suffix="Zoom: 0-1.5x, where the near-depth samples sit",
    )
    keep = [c for c in ["sample", "cohort", "genome_mean", "frac_depth_0",
                        "covered_fraction", "covered_mean", "concentration"] if c in frame.columns]
    save_df_to_tsv(frame.loc[:, keep], "${params.stem}.tsv")
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'depth_shape_cohort_scatter: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir) {
        error 'depth_shape_cohort_scatter: --user_dir is required (Conda stats env)'
    }
    if (!params.cohort_table) {
        error 'depth_shape_cohort_scatter: --cohort_table is required'
    }
    plot_cohort_depth_shape(file(params.cohort_table, checkIfExists: true))
}
