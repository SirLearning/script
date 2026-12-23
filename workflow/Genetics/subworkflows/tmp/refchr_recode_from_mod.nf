#!/usr/bin/env nextflow
/*
 * Recode an already merged, arm-labelled test set onto linear chromosomes as a
 * new mod.
 *
 * `test_wap_refchr` is the linear-chromosome recode of `test_wap`: same variants,
 * same samples, only `#CHROM` moves from the numeric arm id (1, 13, 2, ...) to the
 * chromosome name (`chr1A`, `chr2A`, ...). This entry makes that step available for
 * any other merged arm set, e.g. `test_hex` -> `test_hex_refchr`, so a new ref-chr
 * mod does not need a bespoke Nextflow script or a re-extract from `main_raw`.
 *
 * Inputs are the published `*_test.plink2.{pgen,psam,pvar}` of `--source_mod`.
 * Outputs go to `process/<mod>/` and include both the plink2 pfiles and the PLINK 1
 * bed/bim/fam triple. The source mod is only read.
 *
 *   nextflow run .../subworkflows/tmp/refchr_recode_from_mod.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --source_mod test_hex --mod test_hex_refchr
 */

nextflow.enable.dsl=2

include {
    recode_subgenome_pfile_ref_chromosomes
} from '../../modules/local/genotype/processor/processor_plink2.nf'
include {
    hasMergedSubgenomeTestPfiles
    listMergedSubgenomeTestPfileTuples
} from '../../modules/local/infra/infra_plink_reuse.nf'

params.job = 'test_plink'
params.mod = null
params.source_mod = null

workflow {
    if (!params.output_dir || !params.job || !params.mod || !params.source_mod) {
        error 'refchr_recode_from_mod: --output_dir, --job, --mod and --source_mod are required'
    }
    if (params.mod == params.source_mod) {
        error 'refchr_recode_from_mod: --mod must differ from --source_mod (the source is read-only)'
    }
    if (!params.user_dir) {
        error 'refchr_recode_from_mod: --user_dir is required (Conda stats env)'
    }

    def source_dir = "${params.output_dir}/${params.job}/process/${params.source_mod}"
    if (!hasMergedSubgenomeTestPfiles(source_dir)) {
        error "refchr_recode_from_mod: missing merged *_test.plink2 under ${source_dir}"
    }
    log.info "${params.c_green}ref-chr recode:${params.c_reset} ${source_dir} -> process/${params.mod}"

    Channel
        .from(listMergedSubgenomeTestPfileTuples(source_dir))
        .set { ch_pfile }

    recode_subgenome_pfile_ref_chromosomes(ch_pfile)
}
