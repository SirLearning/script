#!/usr/bin/env nextflow
/*
 * TE metaplots of test_v2 excess-het drops.
 *
 * Three figures, same geometry as the intact-TE profile: 2 kb upstream, the
 * scaled body, and 2 kb downstream, strand-oriented.
 *
 *   all TEs, P < 1e-6, one line per F in --f_values
 *   intact TEs, F = --f_fixed, one line per P in --alphas
 *   all TEs, F = --f_fixed, one line per P in --alphas
 *
 * All TEs are repeat_region, nested_repeat, and repeat_fragment. Intact TEs
 * are status=complete on the first two types, excluding solo-LTR rows.
 * --alphas matches the F=0.95 carrier-het line set. --min_maf keeps only sites
 * whose within-subgenome MAF is above that value; --stem_suffix is appended to
 * the three output names so a filtered set does not replace the unfiltered one.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run workflow/Genetics/subworkflows/tmp/te_drop_profile_panels.nf \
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
params.f_fixed = 0.95
params.alphas = '1e-12,1e-10,1e-8,1e-6,1e-3,0.1'
params.flank_bp = 2000
params.flank_bin_bp = 100
params.body_bins = 20
params.min_maf = 0.0
params.stem_suffix = ''
params.all_f_stem = 'test_v2.all_te.meta_drop.p1e-6'
params.intact_p_stem = 'test_v2.intact_te.meta_drop.f0.95'
params.all_p_stem = 'test_v2.all_te.meta_drop.f0.95'

process plot_te_drop_profile_panels {
    tag "${params.mod}"

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    publishDir "${publish_base}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${publish_base}/info", mode: 'copy', pattern: "*.tsv"

    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '48.GB'
    errorStrategy 'terminate'

    output:
    path "${params.all_f_stem}${params.stem_suffix}.png", emit: all_f_plot
    path "${params.all_f_stem}${params.stem_suffix}.tsv", emit: all_f_table
    path "${params.intact_p_stem}${params.stem_suffix}.png", emit: intact_p_plot
    path "${params.intact_p_stem}${params.stem_suffix}.tsv", emit: intact_p_table
    path "${params.all_p_stem}${params.stem_suffix}.png", emit: all_p_plot
    path "${params.all_p_stem}${params.stem_suffix}.tsv", emit: all_p_table

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.te_drop_profile import run_te_meta_drop_panels

    run_te_meta_drop_panels(
        "${params.gcount_dir}",
        "${params.te_gff}",
        ".",
        subgenomes="${params.subgenomes}",
        f_values="${params.f_values}",
        alpha=float("${params.alpha}"),
        f_fixed=float("${params.f_fixed}"),
        alphas="${params.alphas}",
        flank_bp=int("${params.flank_bp}"),
        flank_bin_bp=int("${params.flank_bin_bp}"),
        body_bins=int("${params.body_bins}"),
        min_maf=float("${params.min_maf}"),
        all_f_stem="${params.all_f_stem}${params.stem_suffix}",
        intact_p_stem="${params.intact_p_stem}${params.stem_suffix}",
        all_p_stem="${params.all_p_stem}${params.stem_suffix}",
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'te_drop_profile_panels: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'te_drop_profile_panels: --user_dir and --src_dir are required'
    }
    if (!params.gcount_dir || !params.te_gff) {
        error 'te_drop_profile_panels: --gcount_dir and --te_gff are required'
    }
    plot_te_drop_profile_panels()
}
