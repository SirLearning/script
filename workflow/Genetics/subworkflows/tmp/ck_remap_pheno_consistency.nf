#!/usr/bin/env nextflow
/*
 * Phenotype consistency of the CK-remap cohort against the other WAP accessions.
 *
 * Traits: days to heading, plant height, thousand-grain weight.
 * The remap table's dict_bam_iid is the phenotype IID (trailing A kept).
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/ck_remap_pheno_consistency.nf \
 *     -c .../nextflow.config \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job phenotype_qc \
 *     --mod ck_remap_consistency
 */

nextflow.enable.dsl=2

params.job = 'phenotype_qc'
params.mod = 'ck_remap_consistency'
params.remap_tsv = '/data/home/tusr1/git/DBone/src/main/resources/curation_dict/curation_germplasm_combine_sample_ck_remap.tsv'
params.heading_pheno = '/data/home/tusr1/01projects/vmap4/00data/13phenotype/wap_days_to_heading.pheno.tsv'
params.height_pheno = '/data/home/tusr1/01projects/vmap4/00data/13phenotype/wap_plant_height.pheno.tsv'
params.tgw_pheno = '/data/home/tusr1/01projects/vmap4/00data/13phenotype/wap_thousand_grain_weight.pheno.tsv'
params.pheno_consistency_prefix = 'ck_remap'
params.pheno_consistency_n_perm = 2000
params.pheno_consistency_seed = 1

include { ck_remap_phenotype_consistency } from '../../modules/local/static/phenotype/phenotype_cohort_consistency.nf'

workflow {
    if (!params.output_dir || !params.user_dir || !params.src_dir) {
        error 'ck_remap_pheno_consistency: --output_dir, --user_dir, and --src_dir are required'
    }
    ck_remap_phenotype_consistency(
        file(params.remap_tsv),
        file(params.heading_pheno),
        file(params.height_pheno),
        file(params.tgw_pheno),
    )
}
