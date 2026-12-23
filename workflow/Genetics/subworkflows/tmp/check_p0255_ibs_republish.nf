#!/usr/bin/env nextflow
/*
 * Republish the four-taxon IBS figures and tables produced run-locally under
 * 18stats.genome/29run_check_p0255_ibs into the stats tree of the data/publish
 * directory, so the plots sit next to the other IBS tracks
 * (stats/test_common_only, stats/ck_remap_ibs_three_way, ...).
 *
 * The producer is a set of run-local Python helpers, not a Nextflow pipeline,
 * and the work directory is on /data while the publish tree is on /data1, so
 * the artefacts are staged by symlink and copied by publishDir (hardlinks
 * cannot cross devices).
 *
 * Launch from a vmap4 run folder:
 *   cd /data/home/tusr1/01projects/vmap4/18stats.genome/<NNrun_ibs_republish>
 *   nextflow run .../subworkflows/tmp/check_p0255_ibs_republish.nf \
 *     -c /data/home/tusr1/git/script/workflow/Genetics/nextflow.config \
 *     --user_dir /data/home/tusr1 \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod check_p0255_ibs \
 *     --source_dir /data/home/tusr1/01projects/vmap4/18stats.genome/29run_check_p0255_ibs
 *
 * Only PNGs and info TSVs are published; per-chromosome logs stay in the run
 * folder.
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'check_p0255_ibs'
params.source_dir = null

process check_p0255_ibs_republish {
    tag "publish ${kind}: ${fname}"
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/${kind}", mode: 'copy'
    cpus 1
    memory '8.GB'
    errorStrategy 'terminate'

    input:
    tuple val(kind), path(fname)

    output:
    path fname, emit: published

    script:
    """
    set -euo pipefail
    test -s "${fname}"
    echo "published ${kind}/${fname} (\$(stat -c%s "${fname}") bytes)"
    """
}

workflow {
    if (!params.output_dir) {
        error 'check_p0255_ibs_republish: --output_dir is required'
    }
    if (!params.source_dir) {
        error 'check_p0255_ibs_republish: --source_dir is required'
    }

    def source = file(params.source_dir)
    if (!source.exists()) {
        error "check_p0255_ibs_republish: source directory not found: ${source}"
    }

    def plots = source.resolve("info").listFiles()
        .findAll { it.name.endsWith(".png") }
        .collect { tuple("plots", it) }
    def tables = source.resolve("info").listFiles()
        .findAll { it.name.endsWith(".tsv") }
        .collect { tuple("info", it) }

    if (!plots && !tables) {
        error "check_p0255_ibs_republish: no PNG or TSV under ${source}/info"
    }
    log.info "Republishing ${plots.size()} PNG and ${tables.size()} TSV to ${params.output_dir}/${params.job}/stats/${params.mod}"

    check_p0255_ibs_republish(channel.fromList(plots + tables))
}
