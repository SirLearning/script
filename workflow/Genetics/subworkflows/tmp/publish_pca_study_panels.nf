#!/usr/bin/env nextflow
/*
 * Publish the project/study-coloured PCA panels for the v3 4DTv cohort.
 *
 * The panels are drawn by plot_pca_study.py in the run folder, because that join
 * needs the merged germplasm export and the published PCA scores together. This
 * entry only copies the finished PNG/TSV into the publish tree, so the write
 * stays on the publishDir path.
 *
 * It republishes only the two new panels per sub-genome plus the sample
 * annotation table. The five panels already under plots/pca (biological status,
 * area, taxonomy, ploidy, variance) are not touched.
 *
 * Layout under popstruct/stats/popstruct_v3_4dtv/:
 *   plots/pca/v3.4dtv.<sg>.pca.pca.population.png
 *   plots/pca/v3.4dtv.<sg>.pca.pca.study.png
 *   info/v3.4dtv.sample.study.tsv
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/publish_pca_study_panels.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job popstruct --mod popstruct_v3_4dtv \
 *     --source_dir .../22popstruct.genome/14run_pca_study_panels
 */

nextflow.enable.dsl=2

params.job = 'popstruct'
params.mod = 'popstruct_v3_4dtv'
params.source_dir = null

process publish_pca_study_panels {
    tag 'publish v3 pca study panels'
    cpus 1
    memory '2.GB'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots/pca", mode: 'copy', pattern: '*.pca.{population,study}.png'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: '*.sample.study.tsv'
    errorStrategy 'terminate'

    input:
    path plots
    path info

    output:
    path '*.png', emit: figures
    path '*.tsv', emit: tables

    script:
    """
    set -euo pipefail
    shopt -s nullglob
    cp -f ${plots}/*.pca.population.png ${plots}/*.pca.study.png .
    cp -f ${info}/*.sample.study.tsv .
    tables=(./*.sample.study.tsv)
    if [ \${#tables[@]} -eq 0 ]; then
        echo "publish_pca_study_panels: no *.sample.study.tsv under ${info}" >&2
        exit 1
    fi
    echo "panels: \$(ls ./*.png | wc -l)"
    echo "tables: \$(ls ./*.tsv | wc -l)"
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod || !params.source_dir) {
        error 'publish_pca_study_panels: --output_dir, --job, --mod and --source_dir are required.'
    }
    publish_pca_study_panels(
        file("${params.source_dir}/plots/pca", checkIfExists: true),
        file("${params.source_dir}/info", checkIfExists: true),
    )
}
