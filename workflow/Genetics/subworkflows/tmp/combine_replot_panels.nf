#!/usr/bin/env nextflow
/*
 * Re-render the per-pair IBS panels from the published `bins.<sg>.tsv`.
 *
 * Styling-only changes (legend placement, guide colours, dashed gap markers) do
 * not need the genotypes again: the bin table already holds the plotted values
 * and the `is_tested` mask. This entry walks `plots/pair_plots/<S1>__<S2>/` and
 * redraws `{A,B,D}.png`, leaving the tables untouched.
 *
 * The pair list is split into `--shards` processes because a render is ~2.5 s per
 * figure and reading 500 bin tables per set from `/data1` dominates wall time.
 * Each shard publishes on completion, so figures appear progressively instead of
 * only once the whole set is done.
 *
 *   cd /data/home/tusr1/01projects/vmap4/18stats.genome/<NNrun>_combine_replot
 *   nextflow run .../subworkflows/tmp/combine_replot_panels.nf \
 *     -c .../nextflow.config \
 *     --job test_plink --mod test_common_inter \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 --shards 8
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = null
params.shards = 8
params.pair_plot_dir = 'pair_plots'
params.bin_mb = 1.0
params.min_comp = 50
params.merge_cutoff = 0.999
params.low_max = 0.98
params.high_min = 0.995

process combine_replot_panels {
    tag "replot combine panels: ${params.mod} shard ${shard}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '8.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', pattern: "${params.pair_plot_dir}/*/*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "combine_replot_panels.shard*.log"

    input:
    tuple val(shard), val(folders)

    output:
    path "${params.pair_plot_dir}/*/*.png", emit: panels
    path "combine_replot_panels.shard${shard}.log", emit: logs

    script:
    def pair_root = "${params.output_dir}/${params.job}/stats/${params.mod}/plots/${params.pair_plot_dir}"
    def folder_list = folders.collect { "'" + it + "'" }.join(', ')
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    sys.stdout = open("combine_replot_panels.shard${shard}.log", "w", buffering=1)
    sys.stderr = sys.stdout
    from genetics.genomics.sample.combine_low_ibs_segments import replot_pair_folders

    replot_pair_folders(
        "${pair_root}",
        "${params.pair_plot_dir}",
        folders=[${folder_list}],
        bin_mb=${params.bin_mb},
        min_comp=${params.min_comp},
        merge_cutoff=${params.merge_cutoff},
        low_max=${params.low_max},
        high_min=${params.high_min},
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'combine_replot_panels: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'combine_replot_panels: --user_dir and --src_dir are required'
    }
    def pair_root = "${params.output_dir}/${params.job}/stats/${params.mod}/plots/${params.pair_plot_dir}"
    def dir = new File(pair_root)
    if (!dir.isDirectory()) {
        error "combine_replot_panels: no pair_plots directory at ${pair_root}"
    }
    def names = dir.listFiles()
        .findAll { it.isDirectory() }
        .collect { it.name }
        .sort()
    if (!names) {
        error "combine_replot_panels: ${pair_root} has no pair folders"
    }
    def n = Math.max(1, Math.min(params.shards.toInteger(), names.size()))
    log.info "combine_replot_panels: ${names.size()} folders in ${n} shards"
    def shards = (0..<n).collect { index ->
        tuple(index, names.findAll { names.indexOf(it) % n == index })
    }
    combine_replot_panels(channel.fromList(shards))
}
