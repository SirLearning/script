#!/usr/bin/env nextflow
/*
 * Apply the merge-decision rule to an existing combine low-IBS scan.
 *
 * Reads the published per-pair window summary (which already carries the
 * genome-wide IBS, longest germplasm-private run, per-chromosome private share
 * and total private distance) and writes one decision row per pair:
 *
 *   merge                 every gate inside the calibrated budget
 *   review                global IBS between the merge bar and the reject floor,
 *                         with no long or oversized private segment
 *   keep_separate         broken global IBS, or a private run / private share
 *                         beyond the tolerance
 *   insufficient_coverage the lower-coverage member is below the depth floor
 *
 * No genotypes are read, so this is cheap to re-run after changing a gate.
 *
 *   cd /data/home/tusr1/01projects/vmap4/18stats.genome/<NNrun>_combine_merge_decision
 *   nextflow run .../subworkflows/tmp/combine_merge_decision.nf \
 *     -c .../nextflow.config \
 *     --user_dir /data/home/tusr1 --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod test_common_inter
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'test_common_inter'
params.scan_prefix = 'all.sample.combine_low_ibs_segments'
params.decision_prefix = 'all.sample.combine_merge_decision'
params.decision_genome_merge = 0.999
params.decision_genome_review_min = 0.995
params.decision_run_max_mb = 5.0
params.decision_frac_max = 0.01
params.decision_frac_reject = 0.10
params.decision_private_mb_max = 20.0
params.decision_private_mb_reject = 100.0
params.decision_min_coverage = 2.0

process combine_merge_decision {
    tag "merge decision: ${params.mod}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '8.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    path pair_summary

    output:
    path("${params.decision_prefix}.merge_decision.tsv"), emit: decisions
    path("${params.decision_prefix}.merge_decision.summary.tsv"), emit: summary
    path("${params.decision_prefix}.log"), emit: logs

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    sys.stdout = open("${params.decision_prefix}.log", "w", buffering=1)
    sys.stderr = sys.stdout
    from genetics.genomics.sample.combine_low_ibs_segments import write_merge_decisions

    write_merge_decisions(
        summary_path="${pair_summary}",
        output_prefix="${params.decision_prefix}",
        genome_merge=${params.decision_genome_merge},
        genome_review_min=${params.decision_genome_review_min},
        run_max_mb=${params.decision_run_max_mb},
        frac_max=${params.decision_frac_max},
        frac_reject=${params.decision_frac_reject},
        private_mb_max=${params.decision_private_mb_max},
        private_mb_reject=${params.decision_private_mb_reject},
        min_coverage=${params.decision_min_coverage},
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'combine_merge_decision: --output_dir, --job, and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'combine_merge_decision: --user_dir and --src_dir are required'
    }
    def info_dir = "${params.output_dir}/${params.job}/stats/${params.mod}/info"
    def pair_summary = file("${info_dir}/${params.scan_prefix}.pair_summary.tsv", checkIfExists: true)
    combine_merge_decision(pair_summary)
}
