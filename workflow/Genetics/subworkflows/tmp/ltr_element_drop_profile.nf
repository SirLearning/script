#!/usr/bin/env nextflow
/*
 * LTR retrotransposon metaplot of test_v2 excess-het drops.
 *
 * The CLARI-TE GFF gives whole repeat_region rows only, so the terminal LTRs
 * are found from the reference sequence: each complete RLG/RLC element is
 * scanned against itself and the direct repeat at its two ends sets the LTR
 * boundaries. The profile then splits every copy into 2 kb upstream, 5' LTR,
 * internal region, 3' LTR, and 2 kb downstream. LTRs and the internal region
 * are scaled to fixed plot widths; flanks stay in bp. One line per F in
 * --f_values at P < --alpha.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run workflow/Genetics/subworkflows/tmp/ltr_element_drop_profile.nf \
 *     -c workflow/Genetics/nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod test_v2 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --gcount_dir /data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/test_v2/variant \
 *     --te_gff /data/home/tusr1/01projects/vmap4/00data/03ref/annotation/iwgsc_v1.0/iwgsc_refseqv1.0_TransposableElements_2017Mar13.gff3 \
 *     --fasta /data/public_data/wheat/00_genome/reference/IWGSC_ref/iwgsc_refseqv1.0_all_chromosomes/161010_Chinese_Spring_v1.0_pseudomolecules.fasta \
 *     --fasta_fai <run>/cs_v1.fa.fai
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'test_v2'
params.gcount_dir = null
params.te_gff = null
params.fasta = null
params.fasta_fai = null
params.subgenomes = 'A,B,D,Others'
params.f_values = '0.2,0.4,0.6,0.8,0.9'
params.alpha = 1.0e-6
params.flank_bp = 2000
params.ltr_width = 1000
params.internal_width = 4000
params.bin_width = 100
params.workers = 16
params.min_maf = 0.0
params.stem_suffix = ''
params.stem = 'test_v2.ltr_element.meta_drop.p1e-6'

process plot_ltr_element_drop_profile {
    tag "${params.stem}"

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    publishDir "${publish_base}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${publish_base}/info", mode: 'copy', pattern: "*.tsv"

    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '48.GB'
    errorStrategy 'terminate'

    output:
    path "${params.stem}${params.stem_suffix}.png", emit: plot
    path "${params.stem}${params.stem_suffix}.tsv", emit: profile_table
    path "${params.stem}${params.stem_suffix}.regions.tsv", emit: region_table

    script:
    def title_suffix = params.stem_suffix ? ", MAF > ${params.min_maf}".toString() : ''
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.ltr_element_profile import run_ltr_element_drop_profile

    run_ltr_element_drop_profile(
        "${params.gcount_dir}",
        "${params.te_gff}",
        "${params.fasta}",
        "${params.stem}${params.stem_suffix}",
        fai_path="${params.fasta_fai}",
        subgenomes="${params.subgenomes}",
        f_values="${params.f_values}",
        alpha=float("${params.alpha}"),
        flank_bp=int("${params.flank_bp}"),
        ltr_width=int("${params.ltr_width}"),
        internal_width=int("${params.internal_width}"),
        bin_width=int("${params.bin_width}"),
        workers=int("${params.workers}"),
        min_maf=float("${params.min_maf}"),
        title_suffix="${title_suffix}",
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'ltr_element_drop_profile: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'ltr_element_drop_profile: --user_dir and --src_dir are required'
    }
    if (!params.gcount_dir || !params.te_gff || !params.fasta) {
        error 'ltr_element_drop_profile: --gcount_dir, --te_gff and --fasta are required'
    }
    plot_ltr_element_drop_profile()
}
