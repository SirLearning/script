#!/usr/bin/env nextflow
/*
 * Publish per-site depth distributions computed from randomly sampled BAM windows.
 *
 * mosdepth `global.dist.txt` only resolves integer depths, so a shallow BAM collapses
 * into a spike at 0 and the sub-1x structure is invisible. This entry samples random
 * windows per segment contig with `samtools depth -a -s -r` and publishes, per sample:
 *   - <sample>.site_depth.dist.png                  integer per-site depth histogram
 *   - <sample>.site_depth.hist.tsv                  depth / n_sites / fraction / cum
 *   - <sample>.window_mean_depth.dist.png           log-x histogram of window means
 *   - <sample>.window_mean_depth.info.tsv           per-window mean depth
 *   - <sample>.site_depth.summary.tsv               sampling parameters + key fractions
 *
 * With --compare it also overlays every sampled BAM:
 *   - <compare_stem>.absolute.png                   fraction vs absolute depth
 *   - <compare_stem>.relative.png                   fraction vs depth/sample mean
 *   - <compare_stem>.summary.tsv                    shape descriptors + Poisson zero
 *
 * Launch from a vmap4 run folder and log the command in doc/progress/YYYY-MM-DD.md
 * (#### NF replay). Example:
 *   nextflow run .../subworkflows/tmp/bam_site_depth_dist.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job benchmark --mod popdep_bench \
 *     --bams 'P0255=/data/home/tusr1/01projects/vmap4/00data/02bam/bam1/ABD/P0255_deduped.bam'
 */

nextflow.enable.dsl=2

params.job = 'benchmark'
params.mod = 'popdep_bench'
params.publish_subdir = 'bam_site_depth'
params.bams = null
params.windows_per_chr = 100
params.window_bp = 4000
params.seed = 1
params.site_depth_mapq = 0
params.site_depth_min_baseq = 0
params.site_depth_exclude_overlapping_mates = true
params.compare = false
params.compare_stem = 'depth_shape_comparison'
params.compare_highlight = null
params.compare_subdir = null

process sample_bam_site_depth {
    tag "site depth ${sample}"

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    publishDir "${publish_base}/plots/${params.publish_subdir}", mode: 'copy', pattern: "*.png"
    publishDir "${publish_base}/info", mode: 'copy', pattern: "*.tsv"

    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 24
    memory '16.GB'
    errorStrategy 'terminate'

    input:
    tuple val(sample), path(bam, stageAs: 'input.bam'), path(bai, stageAs: 'input.bam.bai')

    output:
    tuple val(sample), path("*.tsv"), emit: info
    tuple val(sample), path("*.png"), emit: plots

    script:
    """
    #!/usr/bin/env python
    import sys

    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.bam_site_depth import run_bam_site_depth_distribution

    run_bam_site_depth_distribution(
        "input.bam",
        ".",
        "${sample}",
        sample="${sample}",
        windows_per_chr=${params.windows_per_chr},
        window_bp=${params.window_bp},
        seed=${params.seed},
        mapq=${params.site_depth_mapq},
        min_baseq=${params.site_depth_min_baseq},
        threads=${task.cpus},
        exclude_overlapping_mates=${params.site_depth_exclude_overlapping_mates ? 'True' : 'False'},
    )
    """
}

process compare_site_depth {
    tag "depth shape ${params.compare_stem}"

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    def compare_subdir = params.compare_subdir ?: params.publish_subdir
    publishDir "${publish_base}/plots/${compare_subdir}", mode: 'copy', pattern: "*.png"
    publishDir "${publish_base}/info", mode: 'copy', pattern: "*.tsv"

    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '8.GB'
    errorStrategy 'terminate'

    input:
    path hist_files

    output:
    path "*.tsv", emit: info
    path "*.png", emit: plots

    script:
    """
    #!/usr/bin/env python
    import sys

    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.bam_site_depth import (
        plot_depth_shape_comparison,
        read_site_depth_hist,
    )

    suffix = ".site_depth.hist.tsv"
    hists = {}
    for path in sorted("${hist_files.join(' ')}".split()):
        name = path.split("/")[-1]
        if not name.endswith(suffix):
            continue
        hists[name[: -len(suffix)]] = read_site_depth_hist(path)

    plot_depth_shape_comparison(
        hists,
        ".",
        "${params.compare_stem}",
        highlight=${params.compare_highlight ? "'" + params.compare_highlight + "'" : 'None'},
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'bam_site_depth_dist: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir) {
        error 'bam_site_depth_dist: --user_dir is required (Conda stats env)'
    }
    if (!params.bams) {
        error 'bam_site_depth_dist: --bams is required, e.g. "P0255=/path/P0255_deduped.bam,CS=/path/x.bam"'
    }

    def entries = params.bams.split(',').collect { it.trim() }.findAll { it }.collect { item ->
        def parts = item.split('=')
        if (parts.size() != 2) {
            error "bam_site_depth_dist: --bams entries must be sample=path, got '${item}'"
        }
        tuple(parts[0].trim(), parts[1].trim())
    }

    Channel.fromList(entries)
        .map { sample, bam_path ->
            tuple(
                sample,
                file(bam_path, checkIfExists: true),
                file("${bam_path}.bai", checkIfExists: true),
            )
        }
        .set { ch_bam }

    sample_bam_site_depth(ch_bam)

    if (params.compare) {
        compare_site_depth(
            sample_bam_site_depth.out.info
                .map { sample, files ->
                    def list = files instanceof List ? files : [files]
                    list.find { f -> f.name == "${sample}.site_depth.hist.tsv" }
                }
                .collect(),
        )
    }
}
