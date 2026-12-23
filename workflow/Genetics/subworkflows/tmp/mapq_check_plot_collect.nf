#!/usr/bin/env nextflow
/*
 * Publish existing mapq_check figure sets next to the frozen 1 Mb tables.
 *
 * Destination:
 *   {output_dir}/{job}/stats/v1_mapq_1mb/plots/mapq_check/<sample>/*.png
 *
 * A sample is included only when process/v1_mapq_1mb has its
 * .mapq_depth_bin.tsv. When both plot trees have that sample, the
 * prefer tree wins (popdep_bench holds the new_D and P0255 redraws).
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'v1_mapq_1mb'
params.prefer_plots = '/data1/dazheng_tusr1/vmap4.VCF.v1/benchmark/stats/popdep_bench/plots/mapq_check'
params.fallback_plots = '/data1/dazheng_tusr1/vmap4.VCF.v1/benchmark/stats/aneuploidy_check/plots/mapq_check'

workflow {
    if (!params.output_dir || !params.mapq_1mb_dir) {
        error 'mapq_check_plot_collect: --output_dir and --mapq_1mb_dir are required'
    }
    def rows = []
    file(params.mapq_1mb_dir).eachFileMatch(~/.+\.mapq_depth_bin\.tsv$/) { tsv ->
        def sample = tsv.name.replace('.mapq_depth_bin.tsv', '')
        def prefer = file("${params.prefer_plots}/${sample}")
        def fallback = file("${params.fallback_plots}/${sample}")
        def src = null
        if (prefer.isDirectory()) {
            src = prefer
        } else if (fallback.isDirectory()) {
            src = fallback
        }
        if (src != null) {
            rows << "${sample}\t${src}"
        }
    }
    if (!rows) {
        error "mapq_check_plot_collect: no plot folders for tables in ${params.mapq_1mb_dir}"
    }
    log.info "mapq_check_plot_collect: ${rows.size()} sample folders"
    publish_mapq_check_plots(rows.join('\n'))
}

process publish_mapq_check_plots {
    tag 'mapq_check_plots'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy'

    input:
    val manifest

    output:
    path 'mapq_check', type: 'dir'

    script:
    """
    mkdir -p mapq_check
    while IFS=\$'\\t' read -r sample src; do
        [ -n "\$sample" ] || continue
        mkdir -p "mapq_check/\${sample}"
        cp -a "\${src}/"*.png "mapq_check/\${sample}/"
    done <<'ENDMANIFEST'
${manifest}
ENDMANIFEST
    find mapq_check -name '*.png' | wc -l
    """
}
