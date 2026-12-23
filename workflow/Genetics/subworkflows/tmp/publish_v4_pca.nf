#!/usr/bin/env nextflow
/*
 * Publish the v4 (ploidy-clean) PCA panels and their tables.
 *
 * The v4 archive already carries trees, ADMIXTURE results and composites; PCA was
 * missing, which left the v4 figures unable to show how the ADMIXTURE clusters sit
 * on the first two axes. This entry adds exactly that, into the same stats tree:
 *
 *   stats/popstruct_v4_4dtv/plots/pca/v4.4dtv.<sg>.pca.<dimension>.png
 *   stats/popstruct_v4_4dtv/info/v4.4dtv.<sg>.pca.{scores,variance}.tsv
 *   stats/popstruct_v4_4dtv/info/v4.4dtv.sample.study.tsv
 *
 * Panels per sub-genome: biological_status, area_coarse, evolution_classified,
 * ploidy, population, study, plus the scree bar -- the same set the v3 archive
 * carries, so the two generations are directly comparable.
 *
 * Outputs are declared as FILE globs and the publishDir carries no pattern. That
 * copies file by file and keeps the relative path, so plots/pca survives; a
 * pattern-less publishDir over a declared *directory* replaces the whole target
 * directory instead, which previously deleted sibling figures.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/publish_v4_pca.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job popstruct --mod popstruct_v4_4dtv \
 *     --user_dir /data/home/tusr1 \
 *     --pca_dir .../22popstruct.genome/22run_v4_pca
 */

nextflow.enable.dsl=2

params.job = 'popstruct'
params.mod = 'popstruct_v4_4dtv'
params.pca_dir = null
// Nextflow caches on input mtime and size; a redrawn PNG can keep its size and be
// skipped. This marker is a val input, so passing a new value forces a republish.
params.force = null

process publish_v4_pca {
    tag 'publish v4 pca'
    cpus 1
    memory '2.GB'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}", mode: 'copy'
    errorStrategy 'terminate'

    input:
    // stageAs is required: the source folder is named 'plots', the same as the
    // declared output prefix. Without renaming, the script would write through a
    // staged symlink back into the source run folder.
    path pca_plots, stageAs: 'pca_src_plots'
    path pca_info, stageAs: 'pca_src_info'
    val force

    output:
    path 'plots/pca/*.png', emit: figures
    path 'info/*.tsv', emit: tables

    script:
    """
    set -euo pipefail
    shopt -s nullglob
    echo "force marker: ${force}"
    mkdir -p plots/pca info
    for f in ${pca_plots}/*.png; do
        cp -f "\$f" plots/pca/
    done
    cp -f ${pca_info}/v4.4dtv.*.png info/ 2>/dev/null || true
    for f in ${pca_info}/*.pca.scores.tsv ${pca_info}/*.pca.variance.tsv \
             ${pca_info}/v4.4dtv.sample.study.tsv; do
        [ -s "\$f" ] && cp -f "\$f" info/
    done
    echo "pca panels: \$(ls plots/pca/*.png 2>/dev/null | wc -l), tables: \$(ls info/*.tsv 2>/dev/null | wc -l)"
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.pca_dir) {
        error 'publish_v4_pca: --output_dir, --job and --pca_dir are required.'
    }
    publish_v4_pca(
        file("${params.pca_dir}/plots/pca", checkIfExists: true),
        file("${params.pca_dir}/info", checkIfExists: true),
        params.force ? "${params.force}" : 'static',
    )
}
