#!/usr/bin/env nextflow
/*
 * Tabix index for existing bgzipped VCFs.
 *
 * format_vcf_bgzip_idx in processor_vcf.nf is not a launchable entry, and on
 * tabix failure it re-bgzips the whole VCF. This workflow only runs
 * `tabix -p vcf` and publishes the .tbi next to the source file.
 * Chromosomes that already have a non-empty .tbi are skipped.
 * Contigs must stay under 512 Mbp (standard .tbi). One chromosome at a time
 * unless --tabix_max_forks is raised.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/vcf_tabix.nf \
 *     -c .../nextflow.config \
 *     --user_dir /data/home/tusr1 \
 *     --vcf_dir .../04runScreens/final/VCF
 */

nextflow.enable.dsl=2

params.vcf_dir = null
params.tabix_threads = 4
params.tabix_max_forks = 1

process index_vcf_tabix {
    tag "tabix ${id}"
    cpus params.tabix_threads
    memory '8 GB'
    maxForks params.tabix_max_forks
    errorStrategy 'ignore'
    stageInMode 'symlink'
    conda "${params.user_dir}/miniconda3/envs/stats"
    publishDir "${params.vcf_dir}",
        mode: 'copy',
        overwrite: false,
        pattern: "*.vcf.gz.tbi"

    input:
    tuple val(id), path(vcf)

    output:
    path("${id}.vcf.gz.tbi"), emit: index

    script:
    """
    set -euo pipefail
    tabix -@ ${task.cpus} -p vcf ${vcf}
    """
}

workflow {
    if (!params.user_dir || !params.vcf_dir) {
        error 'vcf_tabix: --user_dir and --vcf_dir are required'
    }
    def vcf_dir = params.vcf_dir.toString()
    def pending = []
    new File(vcf_dir).listFiles().each { vcf ->
        def name = vcf.getName()
        if (!(name ==~ /chr\d+\.vcf\.gz/)) {
            return
        }
        def id = name - '.vcf.gz'
        def index = new File(vcf_dir, "${name}.tbi")
        if (index.isFile() && index.length() > 0) {
            return
        }
        pending << [id, vcf, vcf.length()]
    }
    if (!pending) {
        log.info "vcf_tabix: every chr*.vcf.gz in ${vcf_dir} already has a .tbi"
    } else {
        pending = pending.sort { a, b -> a[2] <=> b[2] }
        log.info "vcf_tabix: ${pending.size()} chromosomes, smallest first: ${pending.collect { it[0] }.join(' ')}"
        index_vcf_tabix(Channel.fromList(pending.collect { tuple(it[0], file(it[1].toString())) }))
    }
}
