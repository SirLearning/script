#!/usr/bin/env nextflow
/*
 * Convert finished scan3 chromosome VCFs to PLINK2 pfiles.
 *
 * One process per chromosome (``maxForks`` bounded because each task streams a
 * few hundred GB of BGZF and reserves a large PLINK2 workspace). Outputs are
 * published as ``{id}_{out_suffix}.{pgen,psam,pvar}`` under
 * ``{output_dir}/{job}/process/{mod}``, matching the ``chr006_final`` naming
 * used by test_merge_chr6.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/scan3_make_pgen.nf \
 *     -c .../nextflow.config \
 *     --home_dir /data/home/tusr1/01projects/vmap4 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod test_merge_scan3 \
 *     --vcf_dir /data/home/tusr1/01projects/vmap4/04runScreens/26run_scan3_all_stream/out/all/gen3/VCF \
 *     --chromosomes chr002,chr003
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'test_merge_scan3'
params.vcf_dir = null
params.chromosomes = null
params.out_suffix = 'final'
params.chr_set = 42
params.pgen_threads = 12
params.pgen_memory_mb = 120000
params.pgen_max_forks = 2

process scan3_make_pgen {
    tag "scan3 make-pgen: ${id}"
    label 'cpus_8'
    maxForks params.pgen_max_forks
    errorStrategy 'retry'
    maxRetries 1
    conda "${params.user_dir}/miniconda3/envs/stats"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}", mode: 'copy', pattern: "*_${params.out_suffix}.{pgen,psam,pvar}"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(id), path(vcf)

    output:
    tuple val(id), path("${id}_${params.out_suffix}.pgen"), path("${id}_${params.out_suffix}.psam"), path("${id}_${params.out_suffix}.pvar")

    script:
    """
    plink2 --make-pgen \
        --vcf ${vcf} \
        --chr-set ${params.chr_set} \
        --threads ${params.pgen_threads} \
        --memory ${params.pgen_memory_mb} \
        --out ${id}_${params.out_suffix}
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'scan3_make_pgen: --output_dir, --job, and --mod are required'
    }
    if (!params.vcf_dir || !params.chromosomes) {
        error 'scan3_make_pgen: --vcf_dir and --chromosomes are required'
    }
    def ids = params.chromosomes.toString().split(',').collect { it.trim() }.findAll { it }
    if (!ids) {
        error 'scan3_make_pgen: --chromosomes is empty'
    }
    def rows = ids.collect { id ->
        tuple(id, file("${params.vcf_dir}/${id}.vcf.gz", checkIfExists: true))
    }
    scan3_make_pgen(Channel.from(rows))
}
