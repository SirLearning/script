#!/usr/bin/env nextflow
// Bounded full-metadata benchmark before primary parallel production.
nextflow.enable.dsl=2

process run_primary_pilot {
    conda "${params.user_dir}/miniconda3/envs/stats_r"
    cpus 1
    memory '48 GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/analysis_results/pilot_${params.pilot_panel}", mode: 'copy', overwrite: false
    input:
    path bed
    path bim
    path fam
    path sets
    path wap
    path wgs
    path pheno
    path pca
    path gene_model
    path bed_model
    path exclude
    output:
    path 'pilot.tsv'
    path 'pilot.audit.tsv'
    path 'pilot.log'
    path 'pilot.time.txt'
    script:
    """
    set -euo pipefail
    test "\$(sha256sum ${gene_model} | cut -d ' ' -f1)" = '${params.gene_model_sha}'
    test "\$(sha256sum ${bed_model} | cut -d ' ' -f1)" = '${params.bed_model_sha}'
    test "\$(sha256sum ${exclude} | cut -d ' ' -f1)" = '${params.exclude_sha}'
    export R_LIBS_USER=${params.home_dir}/20stats.genome/26run_v1_1_exon_skat_setup/Rlib
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    /usr/bin/time -v -o pilot.time.txt Rscript - > pilot.log 2>&1 <<'RS'
    source('${gene_model}')
    source('${bed_model}')
    run_gene_bed('${params.pilot_panel}.analysis', '${sets}', '${wap}', '${wgs}', '${pheno}', '${pca}',
                 'pilot.tsv', 'pilot.audit.tsv', max_genes=20, exclude_path='${exclude}')
    RS
    """
}

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon' || !(params.pilot_panel in ['A','B','D'])) error 'Expected a primary panel'
    if (!params.gene_model_sha || !params.bed_model_sha || !params.exclude_file || !params.exclude_sha) error 'Pinned code and exclusion hashes are required'
    def root = "${params.output_dir}/${params.job}"
    def base = "${root}/process/${params.mod}"
    def info = "${root}/stats/${params.mod}/info"
    def prefix = "${base}/analysis_input/${params.pilot_panel}.analysis"
    def code = "${params.src_dir}/r/genetics/static"
    run_primary_pilot(file("${prefix}.bed",checkIfExists:true), file("${prefix}.bim",checkIfExists:true), file("${prefix}.fam",checkIfExists:true),
        file("${info}/${params.pilot_panel}.variant_sets.tsv",checkIfExists:true), file("${base}/variant/${params.pilot_panel}.assoc.acount",checkIfExists:true),
        file("${base}/variant/${params.pilot_panel}.wgs_core.acount",checkIfExists:true), file("${base}/sample/wap_v2.pheno.tsv",checkIfExists:true),
        file("${base}/assoc/pca/A.wap.pca.eigenvec",checkIfExists:true), file("${code}/gene_association.R",checkIfExists:true),
        file("${code}/gene_bed_analysis.R",checkIfExists:true), file(params.exclude_file,checkIfExists:true))
}
