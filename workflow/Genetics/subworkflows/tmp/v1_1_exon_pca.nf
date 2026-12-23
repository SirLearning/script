#!/usr/bin/env nextflow
// Reuse the existing WAP PCA process with the common merged-sample keep.
nextflow.enable.dsl=2

include { plink2_wap_pca_covar } from '../../modules/local/static/gwas/gwas_wap.nf'

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    def base = "${params.output_dir}/${params.job}/process/${params.mod}"
    def prefix = 'A_test.plink2'
    def pfile = tuple('A', 'sub_A', prefix, file("${base}/${prefix}.pgen",checkIfExists:true), file("${base}/${prefix}.psam",checkIfExists:true), file("${base}/${prefix}.pvar",checkIfExists:true))
    def keep = file("${base}/sample/assoc.common.keep",checkIfExists:true)
    plink2_wap_pca_covar(channel.value(pfile), keep)
}
