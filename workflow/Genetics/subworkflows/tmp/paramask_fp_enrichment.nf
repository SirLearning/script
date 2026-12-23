#!/usr/bin/env nextflow
/*
 * F-by-P enrichment of ParaMask multicopy calls, per sub-genome.
 *
 * For every grid point (F, -log10 P) this counts how many ParaMask multicopy
 * and single-copy sites the wheat excess-heterozygosity filter would remove, on
 * the test_v2 panel. The BED only marks reference intervals, so it transfers
 * from the 500-sample ParaMask run to the larger panel.
 *
 * Writes under stats/<mod>:
 *   info/  <stem>.fp_sweep.<sg>.tsv, <stem>.fp_summary.tsv,
 *          <stem>.fp_sweep.<sg>.p1e6.slice.tsv
 *   plots/ <stem>.fp_drop_multicopy.<sg>.png, <stem>.fp_drop_singlecopy.<sg>.png,
 *          <stem>.fp_drop_{multicopy,singlecopy}.by_subgenome.png
 *
 * Launch from a vmap4 run folder:
 *   nextflow run workflow/Genetics/subworkflows/tmp/paramask_fp_enrichment.nf \
 *     -c workflow/Genetics/nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod paramask500 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --gcount_dir <.../test_v2/variant> \
 *     --bed_glob "<ParaMask run>/<contig>/<contig>_EMresults.finalClass.bed"
 *     (globbed by Nextflow; the literal star sequences would close this comment)
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'paramask500'
params.gcount_dir = null
params.bed_glob = null
params.stem = 'test_v2.paramask_multicopy.fp'
params.f_grid = '0.05-1.0/0.05'
params.neg_log10_p_grid = '1.0-11.0/0.5'
params.representative_p = 1e-6
params.representative_f = 0.6
params.script_revision = 'fp-grid-2'

process plot_paramask_fp_enrichment {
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
    path "${params.stem}.fp_sweep.*.tsv", emit: sweeps
    path "${params.stem}.fp_summary.tsv", emit: summary
    path "${params.stem}.fp_drop_*.png", emit: plots

    script:
    """
    #!/usr/bin/env python
    import sys

    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.paramask_fp_enrichment import (
        run_paramask_fp_enrichment,
    )


    def parse_grid(spec):
        # "0.05-1.0/0.05" or a plain comma list
        if "-" in spec and "/" in spec:
            span, step = spec.split("/")
            lo, hi = (float(v) for v in span.split("-"))
            step = float(step)
            values, cur = [], lo
            while cur <= hi + 1e-9:
                values.append(round(cur, 6))
                cur += step
            return tuple(values)
        return tuple(float(v) for v in spec.split(",") if v.strip())


    gcount_paths = sorted(str(p) for p in __import__("pathlib").Path("gcount").glob("*.gcount.gcount"))
    if not gcount_paths:
        raise SystemExit("no *.gcount.gcount staged under gcount/")
    bed_paths = sorted(str(p) for p in __import__("pathlib").Path("bed").glob("*_EMresults.finalClass.bed"))
    if not bed_paths:
        raise SystemExit("no ParaMask finalClass.bed staged under bed/")
    print(f"gcount: {len(gcount_paths)}  beds: {len(bed_paths)} (revision ${params.script_revision})")

    run_paramask_fp_enrichment(
        gcount_paths,
        bed_paths,
        "${params.stem}",
        f_grid=parse_grid("${params.f_grid}"),
        neg_log10_p_grid=parse_grid("${params.neg_log10_p_grid}"),
        representative_p=float("${params.representative_p}"),
        representative_f=float("${params.representative_f}"),
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'paramask_fp_enrichment: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'paramask_fp_enrichment: --user_dir and --src_dir are required'
    }
    if (!params.gcount_dir || !params.bed_glob) {
        error 'paramask_fp_enrichment: --gcount_dir and --bed_glob are required'
    }
    gcount_ch = Channel.fromPath("${params.gcount_dir}/*.gcount.gcount").collect()
    bed_ch = Channel.fromPath(params.bed_glob).collect()
    plot_paramask_fp_enrichment(gcount_ch, bed_ch)
}
