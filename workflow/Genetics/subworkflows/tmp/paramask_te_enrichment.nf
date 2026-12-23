#!/usr/bin/env nextflow
/*
 * TE enrichment of ParaMask multicopy regions.
 *
 * Reads every ParaMask finalClass.bed (column 4 == 1 is multicopy), maps the
 * contig coordinates to linear RefSeq v1.0, and compares the fraction of
 * multicopy sites inside a TE feature with the single-copy fraction. Features
 * are all TE, the intact subset, and the largest superfamilies.
 *
 * Two strata are written: all tested test_v2 sites and the MAF >= --min_maf
 * stratum that matches what ParaMask classified.
 *
 * --bed_glob points at the per-contig finalClass.bed files of the ParaMask run.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run workflow/Genetics/subworkflows/tmp/paramask_te_enrichment.nf \
 *     -c workflow/Genetics/nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod paramask500 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --bed_glob <ParaMask run>  (quoted glob for the per-contig finalClass.bed)
 *     --te_gff <.../iwgsc_refseqv1.0_TransposableElements_2017Mar13.gff3> \
 *     --gcount_dir <.../test_v2/variant>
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
params.min_maf_values = '0,0.05'
params.top_superfamilies = 6
params.stem = 'test_v2.paramask_multicopy.te'
// Bump when the library behaviour changes; Nextflow keys the task on this script text.
params.script_revision = 'bp-single-copy-1'

process plot_paramask_multicopy_te {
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
    path "${params.stem}.multicopy_te_enrichment.tsv", emit: enrichment
    path "${params.stem}.multicopy_te_bp.tsv", emit: bp_table
    path "${params.stem}.genome_te_coverage.tsv", emit: coverage
    path "${params.stem}.multicopy_te_fold.*.png", emit: plots

    script:
    """
    #!/usr/bin/env python
    import sys
    from pathlib import Path

    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.paramask_te_enrichment import run_paramask_te_enrichment

    beds = sorted(str(p) for p in Path("bed").glob("chr*/chr*_EMresults.finalClass.bed"))
    if not beds:
        beds = sorted(str(p) for p in Path("bed").glob("*.finalClass.bed"))
    if not beds:
        raise SystemExit("no ParaMask finalClass.bed staged under bed/")
    print(f"ParaMask beds: {len(beds)} (revision ${params.script_revision})")

    run_paramask_te_enrichment(
        beds,
        "${params.te_gff}",
        "${params.gcount_dir}",
        "${params.stem}",
        subgenomes="${params.subgenomes}",
        min_maf_values=[float(v) for v in "${params.min_maf_values}".split(",") if v.strip()],
        fasta_path="${params.fasta}",
        fasta_fai="${params.fasta_fai}",
        top_superfamilies=int("${params.top_superfamilies}"),
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'paramask_te_enrichment: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'paramask_te_enrichment: --user_dir and --src_dir are required'
    }
    if (!params.bed_glob || !params.te_gff || !params.gcount_dir) {
        error 'paramask_te_enrichment: --bed_glob, --te_gff and --gcount_dir are required'
    }
    Channel.fromPath(params.bed_glob).collect()
        .set { beds }
    plot_paramask_multicopy_te(beds)
}
