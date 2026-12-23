#!/usr/bin/env nextflow
/*
 * Per-sub-genome drop curves and MAF-het panels for ParaMask multicopy calls.
 *
 * Four figure families per sub-genome, all on the test_v2 panel:
 *   <stem>.<sg>.drop_vs_f.png       F swept 0-1 at P<1e-6
 *   <stem>.<sg>.drop_vs_p.png       threshold swept at F=0.6
 *   <stem>.<sg>.maf_het.all.*.png           MAF-het heatmap, every tested site
 *   <stem>.<sg>.maf_het.no_multicopy.*.png  same, multicopy sites removed
 *
 * The drop curves use the MAF floor because below it the heterozygosity test has
 * no resolution; the heatmaps keep every site so the low-MAF mass stays visible.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run workflow/Genetics/subworkflows/tmp/paramask_drop_curves.nf \
 *     -c workflow/Genetics/nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod paramask500 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --gcount_dir <.../test_v2 subgenome gcounts> \
 *     --bed_glob "<ParaMask runs>/<contig>/<contig>_EMresults.finalClass.bed"
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'paramask500'
params.gcount_dir = null
params.bed_glob = null
params.stem = 'test_v2.paramask_multicopy'
params.sub_genomes = 'A,B,D'
params.script_revision = 'drop-curves-2'

process plot_paramask_drop_curves {
    tag "${params.stem}"

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    publishDir "${publish_base}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${publish_base}/info", mode: 'copy', pattern: "*.tsv"

    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '32.GB'
    errorStrategy 'terminate'

    input:
    path gcounts, stageAs: 'gcount/*'
    path beds, stageAs: 'bed/*'

    output:
    path "${params.stem}.*.drop_vs_*.png", emit: drop_plots
    path "${params.stem}.*.maf_het.*.png", emit: maf_het_plots
    path "${params.stem}.*.drop_vs_*.tsv", emit: drop_tables
    path "${params.stem}.drop_summary.tsv", emit: summary

    script:
    """
    #!/usr/bin/env python
    import sys
    from pathlib import Path

    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.paramask_drop_curves import (
        run_paramask_drop_curves,
    )

    gcount_paths = sorted(str(p) for p in Path("gcount").glob("*.gcount.gcount"))
    if not gcount_paths:
        raise SystemExit("no *.gcount.gcount staged under gcount/")
    bed_paths = sorted(str(p) for p in Path("bed").glob("*_EMresults.finalClass.bed"))
    if not bed_paths:
        raise SystemExit("no ParaMask finalClass.bed staged under bed/")
    print(f"gcount: {len(gcount_paths)}  beds: {len(bed_paths)} (revision ${params.script_revision})")

    run_paramask_drop_curves(
        gcount_paths,
        bed_paths,
        "${params.stem}",
        sub_genomes=tuple(v for v in "${params.sub_genomes}".split(",") if v.strip()),
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'paramask_drop_curves: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'paramask_drop_curves: --user_dir and --src_dir are required'
    }
    if (!params.gcount_dir || !params.bed_glob) {
        error 'paramask_drop_curves: --gcount_dir and --bed_glob are required'
    }
    gcount_ch = Channel.fromPath("${params.gcount_dir}/*.gcount.gcount").collect()
    bed_ch = Channel.fromPath(params.bed_glob).collect()
    plot_paramask_drop_curves(gcount_ch, bed_ch)
}
