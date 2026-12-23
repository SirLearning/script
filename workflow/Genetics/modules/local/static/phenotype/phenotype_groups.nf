nextflow.enable.dsl=2

/*
 * Do the genetic subgroups of one cohort also separate phenotypically?
 *
 * Group membership comes from a cluster table (e.g. the hom-SNP IBS clusters
 * of the CK-remap IBS run) or any Sample/group TSV. Each trait is drawn
 * against the rest of the panel; a permutation test asks whether the group
 * means are more separated than a random split of the same sizes.
 */

process cohort_phenotype_groups {
    tag "phenotype groups: ${params.mod}"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.groups.summary.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.groups.samples.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/thresholds", mode: 'copy', pattern: "*.groups.th.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"
    conda "${params.user_dir}/miniconda3/envs/stats"
    label 'cpus_1'

    input:
    path remap_tsv
    path groups_tsv
    path heading_pheno
    path height_pheno
    path tgw_pheno

    output:
    path "*.groups.summary.tsv", emit: summary
    path "*.groups.samples.tsv", emit: samples
    path "*.groups.th.tsv", emit: thresholds
    path "*.png", emit: plots
    path "*.log", emit: log

    script:
    def prefix = params.pheno_groups_prefix ?: "ck_remap_groups"
    def n_perm = params.pheno_groups_n_perm ?: 2000
    def seed = params.pheno_groups_seed ?: 1
    """
    #!/usr/bin/env python
    import sys

    sys.stdout = open("${prefix}.phenotype_groups.log", "w")
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.phenotype.cohort_consistency import run_cohort_phenotype_groups

    run_cohort_phenotype_groups(
        "${remap_tsv}",
        "${groups_tsv}",
        [
            {
                "trait_id": "days_to_heading",
                "label": "Days to heading",
                "path": "${heading_pheno}",
                "value_col": "DTH_mean",
            },
            {
                "trait_id": "plant_height",
                "label": "Plant height (cm)",
                "path": "${height_pheno}",
                "value_col": "PH_M_cm_mean",
            },
            {
                "trait_id": "thousand_grain_weight",
                "label": "Thousand-grain weight (g)",
                "path": "${tgw_pheno}",
                "value_col": "GW_M_g1000grn_mean",
            },
        ],
        "${prefix}",
        n_perm=${n_perm},
        seed=${seed},
    )
    """
}
