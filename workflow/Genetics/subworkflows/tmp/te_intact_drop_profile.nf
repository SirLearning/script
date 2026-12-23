#!/usr/bin/env nextflow
/*
 * Intact-TE metaplot of test_v2 excess-het drops.
 *
 * Each CLARI-TE copy with status=complete is an anchor. The x-axis is 2 kb
 * upstream, the scaled element body, and 2 kb downstream, oriented to the
 * element strand. The y-axis is the fraction of test_v2 sites in that bin
 * whose excess-het tail is below --alpha, with one line per F in --f_values.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run workflow/Genetics/subworkflows/tmp/te_intact_drop_profile.nf \
 *     -c workflow/Genetics/nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod test_v2 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --gcount_dir /data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/test_v2/variant \
 *     --te_gff /data/home/tusr1/01projects/vmap4/00data/03ref/annotation/iwgsc_v1.0/iwgsc_refseqv1.0_TransposableElements_2017Mar13.gff3
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'test_v2'
params.gcount_dir = null
params.te_gff = null
params.subgenomes = 'A,B,D,Others'
params.f_values = '0.2,0.4,0.6,0.8,0.9'
params.alpha = 1.0e-6
params.flank_bp = 2000
params.flank_bin_bp = 100
params.body_bins = 20
params.min_maf = 0.0
params.stem_suffix = ''
params.stem = 'test_v2.intact_te.meta_drop.p1e-6'

process plot_intact_te_drop_profile {
    tag "${params.stem}"

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    publishDir "${publish_base}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${publish_base}/info", mode: 'copy', pattern: "*.tsv"

    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '32.GB'
    errorStrategy 'terminate'

    output:
    path "${params.stem}${params.stem_suffix}.png", emit: plot
    path "${params.stem}${params.stem_suffix}.tsv", emit: table

    script:
    def title_suffix = params.stem_suffix ? ", MAF > ${params.min_maf}".toString() : ''
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.te_drop_profile import run_intact_te_drop_profile

    run_intact_te_drop_profile(
        "${params.gcount_dir}",
        "${params.te_gff}",
        "${params.stem}${params.stem_suffix}",
        subgenomes="${params.subgenomes}",
        f_values="${params.f_values}",
        alpha=float("${params.alpha}"),
        flank_bp=int("${params.flank_bp}"),
        flank_bin_bp=int("${params.flank_bin_bp}"),
        body_bins=int("${params.body_bins}"),
        min_maf=float("${params.min_maf}"),
        title_suffix="${title_suffix}",
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'te_intact_drop_profile: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'te_intact_drop_profile: --user_dir and --src_dir are required'
    }
    if (!params.gcount_dir || !params.te_gff) {
        error 'te_intact_drop_profile: --gcount_dir and --te_gff are required'
    }
    plot_intact_te_drop_profile()
}
