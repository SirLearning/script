#!/usr/bin/env nextflow
/*
 * Compare mean versus BLUE association tables for the rebuilt WAP sets.
 * Common-variant GLM/GCTA live under --common_assoc_dir.
 * Gene burden tables live under --exon_assoc_dir.
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'test_pheno_process'
params.common_assoc_dir = null
params.exon_assoc_dir = null

process compare_mean_blue {
    tag "mean vs BLUE"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod ?: 'test_pheno_process'}/info", mode: 'copy', pattern: "*.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod ?: 'test_pheno_process'}/plots", mode: 'copy', pattern: "*.png"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '32.GB'
    errorStrategy 'terminate'

    output:
    path "mean_blue.tsv", emit: table
    path "*.png", optional: true, emit: plots

    script:
    """
    python - <<'PY'
import sys
sys.path.insert(0, "${params.src_dir}/python")
from genetics.gwas.mean_blue import run_mean_blue_compare
run_mean_blue_compare(
    "${params.common_assoc_dir}",
    "${params.exon_assoc_dir}",
    "mean_blue",
)
PY
    """
}

workflow {
    if (!params.output_dir || !params.user_dir || !params.src_dir) {
        error 'wap_f3_mean_blue_compare: --output_dir, --user_dir and --src_dir are required.'
    }
    if (!params.common_assoc_dir || !params.exon_assoc_dir) {
        error 'wap_f3_mean_blue_compare: --common_assoc_dir and --exon_assoc_dir are required.'
    }
    compare_mean_blue()
}
