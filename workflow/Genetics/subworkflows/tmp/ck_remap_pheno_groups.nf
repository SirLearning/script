#!/usr/bin/env nextflow
/*
 * Do the CK-remap genetic subgroups carry distinct phenotypes?
 *
 * Groups are the hom-SNP IBS clusters from the CK IBS run, so this asks
 * whether the 16-sample block, the P1574A/P1878A pair and P0366 differ on
 * days to heading, plant height or thousand-grain weight.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/ck_remap_pheno_groups.nf \
 *     -c .../nextflow.config \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job phenotype_qc --mod ck_remap_groups
 */

nextflow.enable.dsl=2

params.job = 'phenotype_qc'
params.mod = 'ck_remap_groups'
params.remap_tsv = '/data/home/tusr1/git/DBone/src/main/resources/curation_dict/curation_germplasm_combine_sample_ck_remap.tsv'
params.groups_tsv = '/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/stats/ck_remap_ibs/info/ck_remap.sample.cohort_ibs.clusters.tsv'
params.heading_pheno = '/data/home/tusr1/01projects/vmap4/00data/13phenotype/wap_days_to_heading.pheno.tsv'
params.height_pheno = '/data/home/tusr1/01projects/vmap4/00data/13phenotype/wap_plant_height.pheno.tsv'
params.tgw_pheno = '/data/home/tusr1/01projects/vmap4/00data/13phenotype/wap_thousand_grain_weight.pheno.tsv'
params.pheno_groups_prefix = 'ck_remap_groups'
params.pheno_groups_n_perm = 2000
params.pheno_groups_seed = 1

include { cohort_phenotype_groups } from '../../modules/local/static/phenotype/phenotype_groups.nf'

workflow {
    if (!params.output_dir || !params.user_dir || !params.src_dir) {
        error 'ck_remap_pheno_groups: --output_dir, --user_dir, and --src_dir are required'
    }
    cohort_phenotype_groups(
        file(params.remap_tsv, checkIfExists: true),
        file(params.groups_tsv, checkIfExists: true),
        file(params.heading_pheno, checkIfExists: true),
        file(params.height_pheno, checkIfExists: true),
        file(params.tgw_pheno, checkIfExists: true),
    )
}
