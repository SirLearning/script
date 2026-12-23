#!/usr/bin/env nextflow
/*
 * Per-chromosome pfile and bfile from finished scan3 VCFs.
 *
 * Same plink2 flags as format_vcf_plink (the main_raw conversion):
 *   plink2 --vcf --chr-set 44 --allow-extra-chr --make-pgen --max-alleles 2
 *   plink2 --pfile --make-bed
 * Names match main_raw: chrNNN.plink2.{pgen,psam,pvar} and chrNNN.plink.{bed,bim,fam}.
 *
 * publishDir mode is move. The Nextflow -work-dir must be on the same
 * filesystem as --output_dir, or the move falls back to a copy.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/main_v1_from_vcf.nf \
 *     -c .../nextflow.config \
 *     -work-dir /data1/dazheng_tusr1/nf_work/36run_main_v1 \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod main_v1 \
 *     --vcf_dir .../34run_scan3_all_v2/out/all/gen3/VCF \
 *     --exclude chr035
 * A later chromosome uses --only, which overrides --exclude:
 *     --only chr035 --pgen_max_forks 1
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'main_v1'
params.vcf_dir = null
params.exclude = 'chr035'
params.only = ''
params.pgen_threads = 32
params.pgen_memory_mb = 163840
params.pgen_max_forks = 4

process format_main_v1_plink {
    tag "main_v1 ${id}"
    cpus params.pgen_threads
    memory "${params.pgen_memory_mb} MB"
    maxForks params.pgen_max_forks
    errorStrategy 'retry'
    maxRetries 1
    stageInMode 'symlink'
    conda "${params.user_dir}/miniconda3/envs/stats"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}",
        mode: 'move',
        overwrite: false,
        pattern: "*.{bed,bim,fam,pgen,psam,pvar}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs",
        mode: 'move',
        overwrite: false,
        pattern: "*.log"

    input:
    tuple val(id), path(vcf)

    output:
    tuple val(id),
        path("${id}.plink.bed"), path("${id}.plink.bim"), path("${id}.plink.fam"),
        path("${id}.plink2.pgen"), path("${id}.plink2.psam"), path("${id}.plink2.pvar"),
        emit: plink
    path "*.log", emit: logs

    script:
    """
    set -euo pipefail
    plink2 --vcf ${vcf} \\
        --chr-set 44 \\
        --allow-extra-chr \\
        --make-pgen \\
        --max-alleles 2 \\
        --threads ${task.cpus} \\
        --memory ${params.pgen_memory_mb} \\
        --out ${id}.plink2
    plink2 --pfile ${id}.plink2 \\
        --make-bed \\
        --threads ${task.cpus} \\
        --memory ${params.pgen_memory_mb} \\
        --out ${id}.plink
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod || !params.vcf_dir || !params.user_dir) {
        error 'main_v1_from_vcf: --output_dir, --job, --mod, --vcf_dir, and --user_dir are required'
    }
    def exclude = params.exclude.toString().split(',').collect { it.trim() }.findAll { it } as Set
    def only = params.only.toString().split(',').collect { it.trim() }.findAll { it } as Set
    def publish = file("${params.output_dir}/${params.job}/process/${params.mod}")
    publish.mkdirs()
    def pending = []
    // nextflow.file.FileHelper.listFiles() returns null here; use java.io.File.
    new File(params.vcf_dir.toString()).listFiles().each { vcf ->
        def name = vcf.getName()
        if (!(name ==~ /chr\d+\.vcf\.gz/)) {
            return
        }
        def id = name - '.vcf.gz'
        if (only) {
            if (!(id in only)) {
                return
            }
        } else if (id in exclude) {
            return
        }
        def have_b = ['bed', 'bim', 'fam'].every { ext ->
            file("${publish}/${id}.plink.${ext}").exists()
        }
        def have_p = ['pgen', 'psam', 'pvar'].every { ext ->
            file("${publish}/${id}.plink2.${ext}").exists()
        }
        if (have_b && have_p) {
            return
        }
        pending << [id, vcf, vcf.length()]
    }
    if (!pending) {
        log.info "main_v1: no chromosomes left (only ${only}, excluded ${exclude})"
    } else {
        pending = pending.sort { a, b -> a[2] <=> b[2] }
        log.info "main_v1: ${pending.size()} chromosomes, smallest first: ${pending.collect { it[0] }.join(' ')}"
        format_main_v1_plink(Channel.fromList(pending.collect { tuple(it[0], file(it[1].toString())) }))
    }
}
