#!/usr/bin/env nextflow
/*
 * Three-way IBS view: random pairs, curation combine-map pairs, and a named
 * cohort (CK remap), all scored on the same published square matrices.
 *
 * Reads the CK pair table's data source (process/{source_mod}/{ibs,ibs_hom_snp}
 * plus stats/{source_mod}/info random reference) so the three distributions
 * share one axis. The combine pairs are expanded from combine_map.tsv groups.
 * This is the live CK distribution publish tree (stats/ck_remap_ibs_three_way).
 * Cohort heatmaps stay in cohort_pair_ibs_compare.nf under stats/ck_remap_ibs.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/cohort_combine_ibs_three_way.nf \
 *     -c .../nextflow.config \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --source_mod test_common_only --out_mod ck_remap_ibs_three_way
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.source_mod = 'test_common_only'
params.out_mod = 'ck_remap_ibs_three_way'
params.cohort_tsv = '/data/home/tusr1/git/DBone/src/main/resources/curation_dict/curation_germplasm_combine_sample_ck_remap.tsv'
params.combine_map = '/data/home/tusr1/git/script/src/resource/sample_combine/combine_map.tsv'
params.cohort_label = 'CK remap'
params.three_way_prefix = 'ck_remap'
params.cohort_id_columns = 'dict_bam_iid,germplasm_combine_name'
params.ploidy_group = 'AABBDD'
params.bins = 60
params.ibs_samples = null
params.ibs_random_pairs = null
params.ibs_dir = null
params.hom_dir = null

process cohort_combine_ibs_three_way {
    tag "three-way IBS: ${params.cohort_label}"
    label 'cpus_4'
    memory '16.GB'
    errorStrategy 'terminate'
    conda "${params.user_dir}/miniconda3/envs/stats"
    publishDir "${params.output_dir}/${params.job}/stats/${params.out_mod}/info", mode: 'copy', pattern: "*.{pairs,summary,inputs}.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.out_mod}/thresholds", mode: 'copy', pattern: "*.th.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.out_mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.out_mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    path cohort
    path combine_map
    path samples
    path random_pairs
    val ibs_dir
    val hom_dir

    output:
    path("${params.three_way_prefix}.cohort.pairs.tsv"), emit: cohort_pairs
    path("${params.three_way_prefix}.combine.pairs.tsv"), emit: combine_pairs
    path("${params.three_way_prefix}.three_way.summary.tsv"), emit: summary
    path("${params.three_way_prefix}.three_way.inputs.tsv"), emit: inputs
    path("${params.three_way_prefix}.three_way.th.tsv"), emit: thresholds
    path("${params.three_way_prefix}.three_way*.png"), emit: plots
    path("${params.three_way_prefix}.three_way.log"), emit: log

    script:
    def prefix = params.three_way_prefix
    """
    #!/usr/bin/env python
    import sys
    sys.stdout = open("${prefix}.three_way.log", "w", buffering=1)
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.sample.combine_ibs_validate import run_cohort_combine_ibs_compare

    run_cohort_combine_ibs_compare(
        "${cohort}",
        "${combine_map}",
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
        ploidy_group="${params.ploidy_group}",
        bins=${params.bins},
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.source_mod) {
        error 'cohort_combine_ibs_three_way: --output_dir, --job, and --source_mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'cohort_combine_ibs_three_way: --user_dir and --src_dir are required'
    }

    def stats_dir = "${params.output_dir}/${params.job}/stats/${params.source_mod}"
    def samples_path = params.ibs_samples ?: "${stats_dir}/info/all.sample.identity.ploidy_group_ibs.samples.tsv"
    def random_pairs_path = params.ibs_random_pairs ?: "${stats_dir}/info/all.sample.identity.ploidy_group_ibs.pairs.tsv"
    def ibs_dir = params.ibs_dir ?: "${params.output_dir}/${params.job}/process/${params.source_mod}/ibs"
    def hom_dir = params.hom_dir ?: "${params.output_dir}/${params.job}/process/${params.source_mod}/ibs_hom_snp"
    if (!file(ibs_dir).exists()) {
        error "cohort_combine_ibs_three_way: IBS directory not found: ${ibs_dir}"
    }
    if (!file(hom_dir).exists()) {
        error "cohort_combine_ibs_three_way: hom-SNP IBS directory not found: ${hom_dir}"
    }
    cohort_combine_ibs_three_way(
        file(params.cohort_tsv, checkIfExists: true),
        file(params.combine_map, checkIfExists: true),
        file(samples_path, checkIfExists: true),
        file(random_pairs_path, checkIfExists: true),
        ibs_dir,
        hom_dir,
    )
}
