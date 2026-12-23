#!/usr/bin/env nextflow
/*
 * ParaMask multicopy sites along transposable elements.
 *
 * Three composition profiles from the same panel: all TEs, intact TEs, and LTR
 * retrotransposons (5' LTR, internal region, 3' LTR). Each bin carries two
 * lines, the share of its assignments that ParaMask calls multicopy and the
 * share it calls single-copy, so the two lines sum to 1.
 *
 * Geometry matches the excess-het element metaplots: 2 kb upstream, the body
 * scaled to the flank width, 2 kb downstream, strand-oriented.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run workflow/Genetics/subworkflows/tmp/paramask_multicopy_profile.nf \
 *     -c workflow/Genetics/nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod paramask500 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --bed_glob <quoted glob for chrNNN_EMresults.finalClass.bed> \
 *     --te_gff <iwgsc_refseqv1.0_TransposableElements_2017Mar13.gff3> \
 *     --gcount_dir <test_v2/variant> \
 *     --fasta <161010_Chinese_Spring_v1.0_pseudomolecules.fasta> \
 *     --fasta_fai <cs_v1.fa.fai>
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'paramask500'
params.bed_glob = null
params.te_gff = null
params.gcount_dir = null
params.fasta = null
params.fasta_fai = null
params.subgenomes = 'A,B,D,Others'
params.flank_bp = 2000
params.flank_bin_bp = 100
params.body_bins = 20
params.ltr_width = 1000
params.internal_width = 4000
params.workers = 16
params.stem = 'test_v2.paramask_multicopy.profile'
params.script_revision = 'profile-1'

process plot_paramask_multicopy_profile {
    tag "${params.stem}"

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    publishDir "${publish_base}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${publish_base}/info", mode: 'copy', pattern: "*.tsv"

    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '48.GB'
    errorStrategy 'terminate'

    input:
    path beds, stageAs: 'bed/*'

    output:
    path "${params.stem}.all_te.png", emit: all_te_plot
    path "${params.stem}.all_te.tsv", emit: all_te_table
    path "${params.stem}.intact_te.png", emit: intact_plot
    path "${params.stem}.intact_te.tsv", emit: intact_table
    path "${params.stem}.ltr.png", emit: ltr_plot
    path "${params.stem}.ltr.tsv", emit: ltr_table

    script:
    """
    #!/usr/bin/env python
    import sys
    from pathlib import Path

    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.paramask_multicopy_profile import run_paramask_multicopy_profiles

    beds = sorted(str(p) for p in Path("bed").glob("chr*/chr*_EMresults.finalClass.bed"))
    if not beds:
        beds = sorted(str(p) for p in Path("bed").glob("*.finalClass.bed"))
    if not beds:
        raise SystemExit("no ParaMask finalClass.bed staged under bed/")
    print(f"ParaMask beds: {len(beds)} (revision ${params.script_revision})")

    run_paramask_multicopy_profiles(
        beds,
        "${params.te_gff}",
        "${params.gcount_dir}",
        "${params.fasta}",
        "${params.fasta_fai}",
        "${params.stem}",
        subgenomes="${params.subgenomes}",
        flank_bp=int("${params.flank_bp}"),
        flank_bin_bp=int("${params.flank_bin_bp}"),
        body_bins=int("${params.body_bins}"),
        ltr_width=int("${params.ltr_width}"),
        internal_width=int("${params.internal_width}"),
        workers=int("${params.workers}"),
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'paramask_multicopy_profile: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'paramask_multicopy_profile: --user_dir and --src_dir are required'
    }
    if (!params.bed_glob || !params.te_gff || !params.gcount_dir || !params.fasta || !params.fasta_fai) {
        error 'paramask_multicopy_profile: --bed_glob, --te_gff, --gcount_dir, --fasta and --fasta_fai are required'
    }
    Channel.fromPath(params.bed_glob).collect().set { beds }
    plot_paramask_multicopy_profile(beds)
}
