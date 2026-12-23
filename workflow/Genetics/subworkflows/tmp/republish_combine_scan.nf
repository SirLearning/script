#!/usr/bin/env nextflow
/*
 * Republish a combine low-IBS scan from an existing work directory.
 *
 * `combine_low_ibs_segments.nf` writes its `*.tsv` summaries through
 * `publishDir`, so a later run with a smaller pair set (for example a
 * `--combine_pair_set extra_only` control launch) would overwrite the full-scan
 * tables in `stats/<mod>/info`. A `-resume` of the original run does not help:
 * a cached task is not re-executed, so its publish step does not run again.
 *
 * This entry copies the tables out of the cached work dir, which keeps the
 * publish tree the only write target and leaves the scan files untouched.
 *
 *   cd /data/home/tusr1/01projects/vmap4/18stats.genome/<NNrun>_republish
 *   nextflow run .../subworkflows/tmp/republish_combine_scan.nf \
 *     -c .../nextflow.config \
 *     --job test_plink --mod test_common_inter \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --source_dir /data/home/tusr1/01projects/vmap4/18stats.genome/41run_.../work/43/9bf1b1...
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = null
params.source_dir = null
params.prefix = 'all.sample.combine_low_ibs_segments'

process republish_combine_scan {
    tag "republish combine scan: ${params.mod}"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    output:
    path "${params.prefix}*.tsv", emit: tables
    path "${params.prefix}*.png", emit: plots
    path "${params.prefix}*.log", emit: logs

    script:
    // The sources are staged by path, not as declared inputs: Nextflow stages an
    // input under its own basename, which would make `cp` a same-file copy.
    """
    set -euo pipefail
    cp ${params.source_dir}/${params.prefix}*.tsv .
    cp ${params.source_dir}/${params.prefix}*.png .
    cp ${params.source_dir}/${params.prefix}*.log .
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod || !params.source_dir) {
        error 'republish_combine_scan: --output_dir, --job, --mod and --source_dir are required'
    }
    def src = params.source_dir
    if (!file("${src}/${params.prefix}.pair_summary.tsv").exists()) {
        error "republish_combine_scan: no ${params.prefix}.pair_summary.tsv under ${src}"
    }
    republish_combine_scan()
}
