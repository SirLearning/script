#!/usr/bin/env nextflow
/*
 * Merged-germplasm heterozygosity before vs after merging, from pooled .het
 * tables instead of pfiles.
 *
 * The per-chromosome ``plink2 --het`` counts are summed per sample within a
 * sub-genome (O(HOM) and OBS_CT are observed counts, so the sum equals what
 * --het reports on the concatenated pfile). This entry takes those pooled
 * tables and runs the same comparison as scan3_merge_het_before_after.nf,
 * without rebuilding or merging pfiles.
 *
 * Publishes under {output_dir}/{job}/stats/{mod}/{info,plots,logs}:
 *   <prefix>.merged.before_after.info.tsv
 *   <prefix>.merged.before_after.summary.info.tsv
 *   <prefix>.merged.before_after.sources.info.tsv
 *   <prefix>.merged.before_after.{scatter,delta,sources}.png
 *   <prefix>.merged.before_after.log
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/scan3_subgenome_before_after.nf \
 *     -c .../nextflow.config \
 *     --home_dir /data/home/tusr1/01projects/vmap4 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod test_merge_scan3 \
 *     --het_before A_before_pooled.het --het_after A_after_pooled.het \
 *     --merge_map final.A.taxaMergeMap.txt \
 *     --output_prefix A_genome --title_prefix "A subgenome scan3"
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'test_merge_scan3'
params.het_before = null
params.het_after = null
params.merge_map = null
params.output_prefix = 'subgenome'
params.title_prefix = ''

process scan3_subgenome_before_after {
    tag "pooled before/after het: ${params.output_prefix}"
    cpus 2
    memory '8.GB'
    errorStrategy 'terminate'
    conda "${params.user_dir}/miniconda3/envs/stats"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.info.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple path(het_before), path(het_after), path(merge_map)

    output:
    path("*.info.tsv"), emit: info
    path("*.png"), emit: plots
    path("${params.output_prefix}.merged.before_after.log"), emit: logs

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.stdout = open("${params.output_prefix}.merged.before_after.log", "w", buffering=1)
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.sample.merge_het_check import run_merged_before_after_check

    run_merged_before_after_check(
        "${het_before}",
        "${het_after}",
        "${merge_map}",
        "${params.output_prefix}",
        info_dir=".",
        plot_dir=".",
        title_prefix="${params.title_prefix}",
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'scan3_subgenome_before_after: --output_dir, --job, and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'scan3_subgenome_before_after: --user_dir and --src_dir are required'
    }
    if (!params.het_before || !params.het_after || !params.merge_map) {
        error 'scan3_subgenome_before_after: --het_before, --het_after and --merge_map are required'
    }
    scan3_subgenome_before_after(
        Channel.value([
            file(params.het_before, checkIfExists: true),
            file(params.het_after, checkIfExists: true),
            file(params.merge_map, checkIfExists: true),
        ])
    )
}
