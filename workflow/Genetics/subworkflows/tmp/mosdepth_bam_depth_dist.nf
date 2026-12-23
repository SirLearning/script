#!/usr/bin/env nextflow
/*
 * Publish per-segment mean depth and per-segment depth-density plots for mosdepth
 * outputs of one or more BAMs.
 *
 * Reads pre-computed `<sample>.bam.mosdepth.{summary,global.dist}.txt` (or the
 * `<sample>.mosdepth.*` variant used by the WAP cohort) and writes, per sample set:
 *   - <stem>.tsv                                  per-segment mean depth table
 *   - <stem>.genome_depth_density.{png,tsv}       length-weighted genome-wide depth curve
 *   - *.png                                       mean depth by segment
 *   - by_chromosome/*.png                         one depth-density plot per segment
 *   - <sample>_depth_density_panels.png           6x7 per-segment panel per sample
 *
 * Launch from a vmap4 run folder and log the command in doc/progress/YYYY-MM-DD.md
 * (#### NF replay). Example:
 *   nextflow run .../subworkflows/tmp/mosdepth_bam_depth_dist.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job benchmark --mod popdep_bench \
 *     --depth_dir /data/home/tusr1/01projects/vmap4/00data/04depth/08WAP \
 *     --samples P0255 \
 *     --stem p0255_mean_depth_by_segment \
 *     --title "Mean sequencing depth by wheat segment (P0255)"
 */

nextflow.enable.dsl=2

params.job = 'benchmark'
params.mod = 'popdep_bench'
params.depth_dir = null
params.samples = null
params.stem = 'mean_depth_by_segment'
params.title = 'Mean sequencing depth by wheat segment'
params.publish_subdir = null
params.chr_subdir = 'by_chromosome'

process plot_depth_dist {
    tag "depth dist ${params.stem}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '8.GB'
    errorStrategy 'terminate'

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    def publish_dir = params.publish_subdir ?: params.stem
    publishDir "${publish_base}/plots/${publish_dir}", mode: 'copy', pattern: "*.png"
    publishDir "${publish_base}/plots/${publish_dir}", mode: 'copy', pattern: "by_chromosome/*.png"
    publishDir "${publish_base}/info", mode: 'copy', pattern: "*.tsv"

    input:
    path mosdepth_files

    output:
    path "*.tsv", emit: info
    path "*.png", emit: plots
    path "${params.chr_subdir}/*.png", emit: chr_plots

    script:
    """
    #!/usr/bin/env python
    import sys

    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.mosdepth_bam_depth_plot import (
        run_mosdepth_bam_depth_plots,
    )

    run_mosdepth_bam_depth_plots(
        ".",
        ".",
        tuple(name.strip() for name in "${params.samples}".split(",") if name.strip()),
        title="${params.title}",
        stem="${params.stem}",
        chr_subdir="${params.chr_subdir}",
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'mosdepth_bam_depth_dist: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir) {
        error 'mosdepth_bam_depth_dist: --user_dir is required (Conda stats env)'
    }
    if (!params.depth_dir) {
        error 'mosdepth_bam_depth_dist: --depth_dir is required (mosdepth summary/global.dist directory)'
    }
    if (!params.samples) {
        error 'mosdepth_bam_depth_dist: --samples is required (comma-separated sample prefixes)'
    }

    def sample_list = params.samples.split(',').collect { it.trim() }.findAll { it }
    def patterns = sample_list.collectMany { sample ->
        [
            "${params.depth_dir}/${sample}.bam.mosdepth.summary.txt",
            "${params.depth_dir}/${sample}.bam.mosdepth.global.dist.txt",
            "${params.depth_dir}/${sample}.mosdepth.summary.txt",
            "${params.depth_dir}/${sample}.mosdepth.global.dist.txt",
        ]
    }

    mosdepth_files = Channel.fromPath(patterns).collect()
    plot_depth_dist(mosdepth_files)
}
