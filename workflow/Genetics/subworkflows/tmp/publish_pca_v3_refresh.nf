#!/usr/bin/env nextflow
/*
 * Republish the v3 4DTv PCA panels after a cohort-table refresh.
 *
 * The panels are drawn by 16run_v3_meta_refresh/redraw_panels.py from the updated
 * germplasm export (corrected taxonomy, added evolution_classified). This entry
 * copies the finished PNGs and the refreshed cohort table onto the publish tree.
 *
 * Files, not directories: a pattern-less publishDir over a declared directory
 * output replaces that target directory as a whole, which would delete the
 * population/study panels and the composite figures that live beside them (that
 * happened on 2026-12-11 when publish_v3_composites was re-run).
 *
 * Layout under popstruct/stats/popstruct_v3_4dtv/:
 *   plots/pca/v3.4dtv.<sg>.pca.pca.{biological_status,evolution_classified,
 *                                   area_coarse,taxonomy,ploidy,variance}.png
 *   info/v3.4dtv.sample.popstruct.meta.tsv
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/publish_pca_v3_refresh.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job popstruct --mod popstruct_v3_4dtv \
 *     --source_dir .../22popstruct.genome/16run_v3_meta_refresh
 */

nextflow.enable.dsl=2

params.job = 'popstruct'
params.mod = 'popstruct_v3_4dtv'
params.source_dir = null

process publish_pca_v3_refresh {
    tag 'publish v3 pca refresh'
    cpus 1
    memory '2.GB'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots/pca", mode: 'copy', pattern: '*.pca.pca.*.png'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: '*.meta.tsv'
    errorStrategy 'terminate'

    input:
    path src_plots, stageAs: 'src_plots'
    path src_info, stageAs: 'src_info'

    output:
    path '*.pca.pca.*.png', emit: figures
    path '*popstruct.meta.tsv', emit: tables

    script:
    """
    set -euo pipefail
    shopt -s nullglob
    cp -f ${src_plots}/*.pca.pca.*.png .
    cp -f ${src_info}/*popstruct.meta.tsv .
    if [ ! -s v3.4dtv.sample.popstruct.meta.tsv ]; then
        echo "publish_pca_v3_refresh: no *popstruct.meta.tsv under ${src_info}" >&2
        exit 1
    fi
    echo "panels: \$(ls ./*.png | wc -l)"
    echo "tables: \$(ls ./*.tsv | wc -l)"
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod || !params.source_dir) {
        error 'publish_pca_v3_refresh: --output_dir, --job, --mod and --source_dir are required.'
    }
    publish_pca_v3_refresh(
        file("${params.source_dir}/plots/pca", checkIfExists: true),
        file("${params.source_dir}/info", checkIfExists: true),
    )
}
