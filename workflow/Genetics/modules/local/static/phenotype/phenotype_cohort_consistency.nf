nextflow.enable.dsl=2

/*
 * Compare one remap cohort with the other accessions on phenotype means.
 *
 * Tightness is the within-group SD (one trait) and the mean pairwise
 * distance after z-scoring (all traits). Both are ranked against
 * size-matched draws from the other accessions.
 */

process ck_remap_phenotype_consistency {
    tag "ck remap phenotype consistency"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.sample.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.dispersion.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.null.draws.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/thresholds", mode: 'copy', pattern: "*.th.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"
    conda "${params.user_dir}/miniconda3/envs/stats"
    label 'cpus_1'

    input:
    path remap_tsv
    path heading_pheno
    path height_pheno
    path tgw_pheno

    output:
    path "*.png", emit: plots
    path "*.sample.tsv", emit: samples
    path "*.dispersion.tsv", emit: dispersion
    path "*.null.draws.tsv", emit: nulls
    path "*.th.tsv", emit: thresholds
    path "*.log", emit: log

    script:
    def prefix = params.pheno_consistency_prefix ?: "ck_remap"
    def n_perm = params.pheno_consistency_n_perm ?: 2000
    def seed = params.pheno_consistency_seed ?: 1
    """
    #!/usr/bin/env python
    import sys

    sys.stdout = open("${prefix}.cohort_consistency.log", "w")
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.phenotype.cohort_consistency import run_cohort_phenotype_consistency

    run_cohort_phenotype_consistency(
        "${remap_tsv}",
        [
            {
                "trait_id": "days_to_heading",
                "label": "Days to heading",
                "path": "${heading_pheno}",
                "value_col": "DTH_mean",
                "year_cols": ["DTH_2018", "DTH_2019", "DTH_2020"],
            },
            {
                "trait_id": "plant_height",
                "label": "Plant height (cm)",
                "path": "${height_pheno}",
                "value_col": "PH_M_cm_mean",
                "year_cols": ["PH_M_cm_2018", "PH_M_cm_2019", "PH_M_cm_2020"],
            },
            {
                "trait_id": "thousand_grain_weight",
                "label": "Thousand-grain weight (g)",
                "path": "${tgw_pheno}",
                "value_col": "GW_M_g1000grn_mean",
                "year_cols": ["GW_M_g1000grn_2018", "GW_M_g1000grn_2019", "GW_M_g1000grn_2020"],
            },
        ],
        "${prefix}",
        n_perm=${n_perm},
        seed=${seed},
    )
    """
}
