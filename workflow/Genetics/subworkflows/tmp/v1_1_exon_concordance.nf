#!/usr/bin/env nextflow
// Independently compare representative extracted hardcalls to their source.
nextflow.enable.dsl=2

process concordance {
    tag "$id"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '24 GB'
    maxForks 3
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', overwrite: false, pattern: '*.concordance.*'
    input:
    tuple val(id), path(pgen), path(pvar), path(psam), path(source_pgen, stageAs:'source/*'), path(source_pvar, stageAs:'source/*'), path(source_psam, stageAs:'source/*')
    output:
    path "${id}.concordance.log"
    path "${id}.concordance.pdiff"
    script:
    """
    set -euo pipefail
    plink2 --pfile ${id}.exon.plink2 --pgen-diff source/${id}.plink2 include-missing \\
        --allow-extra-chr --threads ${task.cpus} --memory 20000 --out ${id}.concordance
    awk 'END { if (NR != 1) exit 1 }' ${id}.concordance.pdiff
    """
}

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    def base = "${params.output_dir}/${params.job}/process"
    def jobs = ['chr000','chr001','chr005'].collect { id ->
        def dst = "${base}/${params.mod}/arms/${id}.exon.plink2"
        def src = "${base}/v1_check_mac/${id}.plink2"
        tuple(id, file("${dst}.pgen", checkIfExists:true), file("${dst}.pvar", checkIfExists:true), file("${dst}.psam", checkIfExists:true), file("${src}.pgen", checkIfExists:true), file("${src}.pvar", checkIfExists:true), file("${src}.psam", checkIfExists:true))
    }
    concordance(Channel.fromList(jobs))
}
