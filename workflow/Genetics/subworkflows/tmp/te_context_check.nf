#!/usr/bin/env nextflow
/*
 * TE context around test_v2 excess-het drops.
 *
 * Answers whether the 2 kb flanks used in the TE metaplots are usable in a
 * genome that is mostly repeat: measures genome TE coverage, how much of each
 * intact copy's flank falls inside any TE, the dropped rate inside TE versus
 * outside, the dropped rate by distance to the nearest TE, and the intact-TE
 * profile with flank assignments limited to TE-free sites.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run workflow/Genetics/subworkflows/tmp/te_context_check.nf \
 *     -c workflow/Genetics/nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod test_v2 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --gcount_dir <.../test_v2/variant> \
 *     --te_gff <.../iwgsc_refseqv1.0_TransposableElements_2017Mar13.gff3> \
 *     --fasta <.../161010_Chinese_Spring_v1.0_pseudomolecules.fasta> \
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
params.flank_bin_bp = 100
params.body_bins = 20
params.stem = 'test_v2.te_context.p1e-6'

process plot_te_context_check {
    tag "${params.stem}"

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    publishDir "${publish_base}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${publish_base}/info", mode: 'copy', pattern: "*.tsv"

    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '48.GB'
    errorStrategy 'terminate'

    output:
    path "${params.stem}.clean_flanks.png", emit: plot
    path "${params.stem}.*.tsv", emit: tables

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.te_context_enrichment import run_te_context_check

    run_te_context_check(
        "${params.gcount_dir}",
        "${params.te_gff}",
        "${params.fasta}",
        "${params.fasta_fai}",
        "${params.stem}",
        subgenomes="${params.subgenomes}",
        f_values="${params.f_values}",
        alpha=float("${params.alpha}"),
        flank_bp=int("${params.flank_bp}"),
        flank_bin_bp=int("${params.flank_bin_bp}"),
        body_bins=int("${params.body_bins}"),
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'te_context_check: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'te_context_check: --user_dir and --src_dir are required'
    }
    if (!params.gcount_dir || !params.te_gff || !params.fasta || !params.fasta_fai) {
        error 'te_context_check: --gcount_dir, --te_gff, --fasta and --fasta_fai are required'
    }
    plot_te_context_check()
}
