#!/usr/bin/env nextflow
/*
 * Add the linear-y Fano-ratio panel to an existing bam_quality_screen output.
 *
 * `plot_quality_screen` draws the Fano panel on a log y axis, which squeezes the
 * bulk of the cohort (ratio 0.18-14.3, median ~1.0) into a narrow band. This entry
 * republishes the same panel with a linear y axis, from the per-sample table the
 * screen already publishes, so the cohort mass just above the cutoff is visible.
 *
 * Nothing is recomputed: `*.flagged.tsv` carries genome_mean, fano_site_max_ratio
 * and sample_class for every sample, which is exactly what the panel needs. Use it
 * when only the axis presentation is wanted; a fresh full screen already writes
 * both axes.
 *
 * Launch from a vmap4 run folder and log the command in doc/progress/YYYY-MM-DD.md
 * (#### NF replay):
 *   nextflow run .../subworkflows/tmp/bam_quality_fano_linear_replot.nf \
 *     -c .../nextflow.config \
 *     --user_dir /data/home/tusr1 --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job benchmark --mod popdep_bench \
 *     --table .../stats/popdep_bench/info/bam_quality_screen.flagged.tsv
 */

nextflow.enable.dsl=2

params.job = 'benchmark'
params.mod = 'popdep_bench'
params.publish_subdir = 'bam_quality_screen'
params.table = null
params.stem = 'bam_quality_screen'
params.highlight = 'P0255'
params.ylim_max = 16.0
// Cache key is the rendered script text, and the plot code lives in the library
// (not an input), so editing it does not invalidate a previous task. Bump this
// revision whenever the plotting code changes: it is interpolated into the
// script, which makes Nextflow re-execute the publish task.
params.replot_rev = 1

process bam_quality_fano_linear {
    tag "fano linear panel"

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    publishDir "${publish_base}/plots/${params.publish_subdir}", mode: 'copy', pattern: "*.png"
    publishDir "${publish_base}/logs", mode: 'copy', pattern: "*.log"

    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '16.GB'
    errorStrategy 'terminate'

    input:
    path table

    output:
    path "${params.stem}.fano_ratio_vs_depth.linear.png", emit: png
    path "${params.stem}.fano_linear_replot.log", emit: log

    script:
    """
    #!/usr/bin/env python
    # replot revision: ${params.replot_rev} (part of the task cache key on purpose)
    import sys

    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")
    sys.stdout = open("${params.stem}.fano_linear_replot.log", "w", buffering=1)
    sys.stderr = sys.stdout

    from genetics.genomics.variant.mosdepth_bam_qc_screen import replot_fano_depth_linear

    written = replot_fano_depth_linear(
        "${table}",
        "${params.stem}.fano_ratio_vs_depth.linear.png",
        highlight="${params.highlight ?: ''}" or None,
        ylim=(0.0, ${params.ylim_max}),
    )
    print("wrote", written)
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'bam_quality_fano_linear_replot: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'bam_quality_fano_linear_replot: --user_dir and --src_dir are required'
    }
    def table = params.table
        ?: "${params.output_dir}/${params.job}/stats/${params.mod}/info/${params.stem}.flagged.tsv"
    bam_quality_fano_linear(file(table, checkIfExists: true))
}
