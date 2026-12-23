#!/usr/bin/env nextflow
/*
 * Publish the homoeolog-triad excess-het drop analyses into the stats tree.
 *
 * The three tables were produced by run-local drivers under
 * 01projects/vmap4/20stats.genome:
 *   14run_test_v2_homoeolog_triad       region-level triad enrichment
 *   12run_test_v2_triad_identity        CDS-identity stratification
 *   13run_test_v2_triad_allele_match    homoeolog-base allele match
 *
 * This entry only reads those finished tables, renames them to the
 * `<mod>.<topic>` stats convention, redraws the figures and publishes through
 * publishDir. It does not recompute any statistic, so no site set is re-read
 * and the drop definition is whatever the drivers used (P < 1e-6).
 *
 * Launch from a vmap4 run folder:
 *   nextflow run workflow/Genetics/subworkflows/tmp/triad_drop_publish.nf \
 *     -c workflow/Genetics/nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod test_v2 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --region_dir  <run folder>/14run_test_v2_homoeolog_triad \
 *     --identity_dir <run folder>/12run_test_v2_triad_identity \
 *     --allele_dir  <run folder>/13run_test_v2_triad_allele_match
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'test_v2'
params.region_dir = null
params.identity_dir = null
params.allele_dir = null
params.prefix_region = 'test_v2.triad_region'
params.prefix_identity = 'test_v2.triad_identity'
params.prefix_allele = 'test_v2.triad_allele_match'

process publish_triad_drop {
    tag "${params.mod}"

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    publishDir "${publish_base}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${publish_base}/info", mode: 'copy', pattern: "*.tsv"

    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '8.GB'
    errorStrategy 'terminate'

    output:
    path "*.png", emit: plots
    path "*.tsv", emit: tables

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.triad_drop import publish_triad_drop_suite

    publish_triad_drop_suite(
        "${params.region_dir}",
        "${params.identity_dir}",
        "${params.allele_dir}",
        "${params.prefix_region}",
        "${params.prefix_identity}",
        "${params.prefix_allele}",
        ".",
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'triad_drop_publish: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'triad_drop_publish: --user_dir and --src_dir are required'
    }
    if (!params.region_dir || !params.identity_dir || !params.allele_dir) {
        error 'triad_drop_publish: --region_dir, --identity_dir and --allele_dir are required'
    }
    publish_triad_drop()
}
