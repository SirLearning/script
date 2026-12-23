#!/usr/bin/env nextflow
/*
 * Republish the PLINK 1 bed/bim/fam of an already-published plink2 test set.
 *
 * `recode_refchr` in wap_f3_refchr_extract.nf writes both
 * `<sg>_test.plink2.{pgen,psam,pvar}` and `<sg>_test.plink.{bed,bim,fam}`, but
 * only the plink2 files reached the publish tree, so plink1-only consumers
 * (circos LD blocks, PLINK 1.9 --r2 dprime) cannot read the set. This entry
 * converts the published pfiles and publishes only the plink1 triple, leaving
 * the existing pgen/psam/pvar untouched.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/republish_plink1_from_pfile.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod test_wap_f3_refchr \
 *     --home_dir /data/home/tusr1/01projects/vmap4 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = null
params.subgenomes = 'A,B,D,Others'
params.publish_logs = true

process make_plink1 {
    tag "plink1: ${params.mod} ${sg}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}", mode: 'copy', pattern: "*.{bed,bim,fam}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '8.GB'
    errorStrategy 'terminate'

    input:
    tuple val(sg), path(pgen), path(psam), path(pvar)

    output:
    tuple val(sg), path("${sg}_test.plink.bed"), path("${sg}_test.plink.bim"), path("${sg}_test.plink.fam"), emit: plink1
    path "*.log", emit: logs

    script:
    """
    plink2 --pfile ${sg}_test.plink2 \\
        --allow-extra-chr \\
        --make-bed \\
        --threads ${task.cpus} \\
        --out ${sg}_test.plink
    """
}

workflow {
    if (!params.output_dir || !params.mod || !params.user_dir || !params.src_dir) {
        error 'republish_plink1_from_pfile: --output_dir, --mod, --user_dir and --src_dir are required.'
    }
    def process_dir = "${params.output_dir}/${params.job}/process/${params.mod}"
    def sgs = params.subgenomes.split(',').collect { it.trim() }.findAll { it }

    Channel.fromList(sgs)
        .map { sg ->
            tuple(
                sg,
                file("${process_dir}/${sg}_test.plink2.pgen", checkIfExists: true),
                file("${process_dir}/${sg}_test.plink2.psam", checkIfExists: true),
                file("${process_dir}/${sg}_test.plink2.pvar", checkIfExists: true),
            )
        }
        .set { ch_pfile }

    make_plink1(ch_pfile)
}
