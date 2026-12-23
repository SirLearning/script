#!/usr/bin/env nextflow
/*
 * Score every pair inside a named cohort from the test-set square IBS
 * matrices and compare it with the random within-ploidy pair reference.
 *
 * Published CK figures (2026-12-02): only *heatmap.png under
 * stats/ck_remap_ibs/plots. Histograms, KDEs, and the scatter stay in the
 * work directory. stats/ck_remap_ibs_common_inter and stats/ck_remap_ibs_smoke
 * were removed. Distribution figures for this cohort are
 * cohort_combine_ibs_three_way.nf under stats/ck_remap_ibs_three_way.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/cohort_pair_ibs_compare.nf \
 *     -c .../nextflow.config \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod test_common_only \
 *     --cohort_tsv .../curation_germplasm_combine_sample_ck_remap.tsv \
 *     --cohort_label "CK remap"
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'test_common_only'
params.out_mod = 'ck_remap_ibs'
params.cohort_tsv = '/data/home/tusr1/git/DBone/src/main/resources/curation_dict/curation_germplasm_combine_sample_ck_remap.tsv'
params.cohort_label = 'CK remap'
params.cohort_output_prefix = 'ck_remap.sample.cohort_ibs'
params.cohort_id_columns = 'dict_bam_iid,germplasm_combine_name'
params.cohort_ploidy_group = 'AABBDD'
params.cohort_bins = 60
params.cohort_ibs_thresholds = '0.99'
params.cohort_cluster_metric = 'hom_ibs'
params.cohort_cluster_cutoff = 0.99
params.cohort_samples = null
params.cohort_random_pairs = null
params.cohort_ibs_dir = null
params.cohort_hom_dir = null

process cohort_pair_ibs_compare {
    tag "cohort pair IBS: ${params.cohort_label}"
    label 'cpus_4'
    memory '16.GB'
    errorStrategy 'terminate'
    conda "${params.user_dir}/miniconda3/envs/stats"
    publishDir "${params.output_dir}/${params.job}/stats/${params.out_mod}/info", mode: 'copy', pattern: "*.{samples,pairs,summary,sample_summary,cohort,clusters}.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.out_mod}/thresholds", mode: 'copy', pattern: "*.th.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.out_mod}/plots", mode: 'copy', pattern: "*heatmap.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.out_mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    path cohort
    path samples
    path random_pairs
    val ibs_dir
    val hom_dir

    output:
    path("${params.cohort_output_prefix}.samples.tsv"), emit: members
    path("${params.cohort_output_prefix}.pairs.tsv"), emit: pairs
    path("${params.cohort_output_prefix}.summary.tsv"), emit: summary
    path("${params.cohort_output_prefix}.sample_summary.tsv"), emit: sample_summary
    path("${params.cohort_output_prefix}.clusters.tsv"), emit: clusters
    path("${params.cohort_output_prefix}.cohort.tsv"), emit: cohort_stats
    path("${params.cohort_output_prefix}.th.tsv"), emit: thresholds
    path("${params.cohort_output_prefix}.*.png"), emit: plots
    path("${params.cohort_output_prefix}.log"), emit: log

    script:
    def prefix = params.cohort_output_prefix
    def thresholds = params.cohort_ibs_thresholds
        .toString()
        .split(',')
        .collect { it.trim() }
        .findAll { it }
        .collect { it as double }
    """
    #!/usr/bin/env python
    import sys
    sys.stdout = open("${prefix}.log", "w", buffering=1)
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.sample.combine_ibs_validate import run_cohort_pair_ibs_compare

    run_cohort_pair_ibs_compare(
        "${cohort}",
        "${samples}",
        "${ibs_dir}",
        "${hom_dir}",
        "${random_pairs}",
        "${prefix}",
        cohort_label="${params.cohort_label}",
        id_columns=[
            c.strip()
            for c in "${params.cohort_id_columns}".split(',')
            if c.strip()
        ],
        ploidy_group="${params.cohort_ploidy_group}",
        bins=${params.cohort_bins},
        ibs_thresholds=[${thresholds.join(', ')}],
        cluster_metric="${params.cohort_cluster_metric}",
        cluster_cutoff=${params.cohort_cluster_cutoff},
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'cohort_pair_ibs_compare: --output_dir, --job, and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'cohort_pair_ibs_compare: --user_dir and --src_dir are required'
    }
    def retiredOut = ['ck_remap_ibs_common_inter', 'ck_remap_ibs_smoke']
    if (retiredOut.contains(params.out_mod?.toString())) {
        error "cohort_pair_ibs_compare: stats/${params.out_mod} was removed 2026-12-02. Live CK figures are stats/ck_remap_ibs/*heatmap.png and stats/ck_remap_ibs_three_way."
    }

    def stats_dir = "${params.output_dir}/${params.job}/stats/${params.mod}"
    def samples_path = params.cohort_samples ?: "${stats_dir}/info/all.sample.identity.ploidy_group_ibs.samples.tsv"
    def random_pairs_path = params.cohort_random_pairs ?: "${stats_dir}/info/all.sample.identity.ploidy_group_ibs.pairs.tsv"
    def ibs_dir = params.cohort_ibs_dir ?: "${params.output_dir}/${params.job}/process/${params.mod}/ibs"
    def hom_dir = params.cohort_hom_dir ?: "${params.output_dir}/${params.job}/process/${params.mod}/ibs_hom_snp"
    if (!file(ibs_dir).exists()) {
        error "cohort_pair_ibs_compare: IBS directory not found: ${ibs_dir}"
    }
    if (!file(hom_dir).exists()) {
        error "cohort_pair_ibs_compare: hom-SNP IBS directory not found: ${hom_dir}"
    }
    cohort_pair_ibs_compare(
        file(params.cohort_tsv, checkIfExists: true),
        file(samples_path, checkIfExists: true),
        file(random_pairs_path, checkIfExists: true),
        ibs_dir,
        hom_dir,
    )
}
