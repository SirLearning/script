#!/usr/bin/env nextflow
/*
 * Re-run FastCall3 ``scan3`` (merge per-taxon allele counts) on the rebuild library.
 *
 * Source data are the blib outputs of the ``--blib_MAO 1`` rebuild:
 *   lib        04runScreens/rebuild/vLib/2_1_122798052.lib.gz   (70,059,217 sites)
 *   iac        ../../rebuild/gen/indiCounts/<taxon>/*.iac.gz    (7,675 unmerged taxa)
 *   taxaBamMap 04runScreens/rebuild/vLib/all.A.taxaBamMap.txt
 *
 * ``-p`` supplies the production merge map, so the output VCF carries the 5,588
 * merged germplasm columns instead of the 7,675 source taxa.
 *
 * ``-d`` accepts a region, so only part of the chromosome is genotyped and written.
 * Chromosome 2 of the ``a_iwgscV1`` A reference is 122,798,051 bp, therefore a
 * "200 Mb" request covers the whole chromosome (production timing for a full chr2
 * scan3 was 1d 21h on 5 CPUs). The default region is a 20 Mb prefix instead: about
 * 11 M of the 70 M sites, which is ample for a MAF distribution.
 *
 * Launch from a vmap4 run folder; log in doc/progress/YYYY-MM-DD.md (#### NF replay).
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'test_rebuild_scan3'
params.ref = null
params.taxa_bam_map = null
params.lib = null
params.source_dir = null
params.merge_map = null
params.region = '2:1,20000000'
params.vcf_stem = 'chr002'
params.out_suffix = 'merged'
params.tiger_jar = 'TIGER_F3_20261028.jar'
params.threads = 24
params.memory_gb = 200
params.bgzip_threads = 8
params.scan_midr = 0.2
params.scan_error_rate = 0.05
params.scan_min_MQ = 30
params.scan_min_BQ = 20
params.scan_baq = 0

process rebuild_scan3_merge_region {
    tag "scan3 merge ${params.region}"
    cpus params.threads
    memory "${params.memory_gb}.GB"
    errorStrategy 'terminate'
    conda "${params.user_dir}/miniconda3/envs/tiger"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/vcf", mode: 'copy', pattern: "*.vcf.gz"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    output:
    path("${params.vcf_stem}.${params.out_suffix}.vcf.gz"), emit: vcf
    path("scan3.${params.out_suffix}.log"), emit: log

    script:
    """
    set -euo pipefail
    log=scan3.${params.out_suffix}.log
    {
        echo "scan3 merge on region ${params.region}"
        echo "library (-c)      : ${params.lib}"
        echo "source iac (-o)   : ${params.source_dir}/indiCounts"
        echo "merge map (-p)    : ${params.merge_map}"
        echo "taxaBamMap (-b)   : ${params.taxa_bam_map}"
        echo "reference (-a)    : ${params.ref}"
        echo "tiger jar         : ${params.tiger_jar}"
        echo "threads / memory  : ${params.threads} / ${params.memory_gb} GB"
        echo "system resources before run:"
        echo "  memory: \$(free -h | grep Mem)"
    } > \$log

    java -Xmx${params.memory_gb}g -jar ${params.home_dir}/lib/${params.tiger_jar} \\
        -app FastCall3 \\
        -mod scan3 \\
        -a ${params.ref} \\
        -b ${params.taxa_bam_map} \\
        -c ${params.lib} \\
        -d ${params.region} \\
        -e ${params.scan_baq} \\
        -f ${params.scan_min_MQ} \\
        -g ${params.scan_min_BQ} \\
        -h ${params.scan_error_rate} \\
        -i \$(which samtools) \\
        -j ${params.threads} \\
        -k . \\
        -m ${params.scan_midr} \\
        -o ${params.source_dir} \\
        -p ${params.merge_map} \\
        2>> \$log \\
        | bgzip -c -@ ${params.bgzip_threads} > "${params.vcf_stem}.${params.out_suffix}.vcf.gz"

    echo "scan3 merge finished; wrote ${params.vcf_stem}.${params.out_suffix}.vcf.gz" >> \$log
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'rebuild_scan3_merge_region: --output_dir, --job, and --mod are required'
    }
    if (!params.user_dir || !params.home_dir) {
        error 'rebuild_scan3_merge_region: --user_dir and --home_dir are required'
    }
    [params.ref, params.taxa_bam_map, params.lib, params.source_dir, params.merge_map].each { p ->
        if (!p) {
            error 'rebuild_scan3_merge_region: --ref, --taxa_bam_map, --lib, --source_dir and --merge_map are required'
        }
    }
    rebuild_scan3_merge_region()
}
