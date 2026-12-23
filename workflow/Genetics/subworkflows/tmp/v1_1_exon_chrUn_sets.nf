#!/usr/bin/env nextflow
// Supplemental sets use only the corrected chrUn annotation, under a distinct prefix.
nextflow.enable.dsl=2

include { coding_mask_from_vep; dual_af_from_afreq; variant_sets_build } from '../../modules/local/genotype/stats/stats_cohort.nf'

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    def base = "${params.output_dir}/${params.job}/process/${params.mod}"
    def vep = file("${base}/supplement/chrUn/Others.corrected.vep.tsv",checkIfExists:true)
    def wgs = file("${base}/variant/Others.wgs_core.afreq",checkIfExists:true)
    def wap = file("${base}/variant/Others.assoc.afreq",checkIfExists:true)
    def no_site = file("${projectDir}/../../assets/NO_SITE_ANNO",checkIfExists:true)
    def no_expr = file("${projectDir}/../../assets/NO_GENE_EXPR",checkIfExists:true)
    def mask = coding_mask_from_vep(channel.value(tuple('Others_chrUn', vep))).table
    def af = dual_af_from_afreq(channel.value(tuple('Others_chrUn', wgs, wap))).table
    variant_sets_build(mask.join(af).map { id, coding, freq -> tuple(id, coding, freq, no_site, no_expr) })
}
