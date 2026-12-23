#!/usr/bin/env nextflow
/*
 * MAC-adjusted drop contrast on ParaMask multicopy sites.
 *
 * Complements paramask_drop_curves, which reports a crude multicopy /
 * single-copy drop ratio. This entry adds the MAC-matched Mantel-Haenszel
 * odds ratio with a 95 % interval (the crude ratio is confounded by MAC, and
 * multicopy regions carry more low-MAC sites), the position-class split
 * (HC exon / HC gene non-exon / intergenic) inside each copy class, and the
 * exon-versus-non-exon contrast within multicopy sites.
 *
 * Multicopy membership is by ParaMask reference interval, so every test_v2
 * site on a ParaMask contig gets a verdict. F is swept over --f_values at
 * P < --alpha; the operating point is used for the bar chart and the
 * position-class table.
 *
 * --bed_glob points at the per-contig finalClass.bed files of the ParaMask run.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run workflow/Genetics/subworkflows/tmp/paramask_multicopy_contrast.nf \
 *     -c workflow/Genetics/nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod paramask500 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --bed_glob '<ParaMask run>/chrNNN/chrNNN_EMresults.finalClass.bed' \
 *     --gff /data/public_data/wheat/00_genome/reference/annotation/gene/v1.1/wheat_v1.1_Lulab.gff3 \
 *     --gcount_dir /data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/test_v2/variant \
 *     --triad_table <vmap4>/20stats.genome/14run_test_v2_homoeolog_triad/test_v2.triad_groups.v1.1.tsv
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'paramask500'
params.bed_glob = null
params.gff = null
params.gcount_dir = null
params.triad_table = null
params.subgenomes = 'A,B,D,Others'
params.f_values = '0.2,0.4,0.6,0.8,0.9'
params.alpha = 1.0e-6
params.stem = 'test_v2.paramask_multicopy.contrast'
// Bump when the library behaviour changes; Nextflow keys the task on this script text.
params.script_revision = 'share-6-abc'

process paramask_multicopy_contrast {
    tag "${params.stem}"

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    publishDir "${publish_base}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${publish_base}/info", mode: 'copy', pattern: "*.tsv"

    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '32.GB'
    errorStrategy 'terminate'

    input:
    path beds, stageAs: 'bed/*'

    output:
    path "${params.stem}.contrast.tsv", emit: contrast
    path "${params.stem}.region_class.*.tsv", emit: regions
    path "${params.stem}.region_class.*.png", emit: region_plot
    path "${params.stem}.multicopy_share.*.png", emit: share_plot
    path "${params.stem}.multicopy_share.*.tsv", emit: share_table
    path "${params.stem}.exon_contrast.tsv", emit: exon
    path "${params.stem}.exon_contrast.*.png", emit: exon_plots
    path "${params.stem}.bp_by_class.tsv", emit: bp
    path "*.png", emit: plots

    script:
    """
    #!/usr/bin/env python
    import sys
    from pathlib import Path

    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.paramask_multicopy_contrast import (
        run_paramask_multicopy_contrast,
    )

    beds = sorted(str(p) for p in Path("bed").glob("chr*/chr*_EMresults.finalClass.bed"))
    if not beds:
        beds = sorted(str(p) for p in Path("bed").glob("chr*_EMresults.finalClass.bed"))
    if not beds:
        raise SystemExit("no ParaMask finalClass.bed staged under bed/")
    print(f"ParaMask beds: {len(beds)} (revision ${params.script_revision})")

    triad_table = "${params.triad_table ?: ''}"

    run_paramask_multicopy_contrast(
        beds,
        "${params.gff}",
        "${params.gcount_dir}",
        "${params.stem}",
        subgenomes="${params.subgenomes}",
        f_values=[float(v) for v in "${params.f_values}".split(",") if v.strip()],
        alpha=float("${params.alpha}"),
        triad_table=triad_table or None,
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'paramask_multicopy_contrast: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'paramask_multicopy_contrast: --user_dir and --src_dir are required'
    }
    if (!params.bed_glob || !params.gff || !params.gcount_dir) {
        error 'paramask_multicopy_contrast: --bed_glob, --gff and --gcount_dir are required'
    }
    Channel.fromPath(params.bed_glob).collect()
        .set { beds }
    paramask_multicopy_contrast(beds)
}
