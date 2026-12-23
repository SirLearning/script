#!/usr/bin/env nextflow
// Bounded supplemental chrUn pilot; this is not the production analysis.
nextflow.enable.dsl=2

process run_pilot {
    conda "${params.user_dir}/miniconda3/envs/stats_r"
    cpus 1
    memory '16 GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/supplement/chrUn/${params.pilot_tag ?: 'pilot'}", mode: 'copy', overwrite: false
    input:
    path bed
    path bim
    path fam
    path sets
    path wap_counts
    path wgs_counts
    path pheno
    path pca
    path gene_model
    path bed_model
    output:
    path 'pilot.tsv'
    path 'pilot.audit.tsv'
    path 'pilot.log'
    path 'pilot.time.txt'
    script:
    """
    set -euo pipefail
    export R_LIBS_USER=${params.home_dir}/20stats.genome/26run_v1_1_exon_skat_setup/Rlib
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    /usr/bin/time -v -o pilot.time.txt Rscript - > pilot.log 2>&1 <<'RS'
    source('${gene_model}')
    source('${bed_model}')
    run_gene_bed('Others.analysis', '${sets}', '${wap_counts}', '${wgs_counts}',
                 '${pheno}', '${pca}', 'pilot.tsv', 'pilot.audit.tsv', max_genes=20)
    RS
    """
}

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    if (params.pilot_tag && !(params.pilot_tag in ['pilot','pilot_liu'])) error 'Invalid pilot tag'
    def base = "${params.output_dir}/${params.job}/process/${params.mod}"
    def info = "${params.output_dir}/${params.job}/stats/${params.mod}/info"
    def prefix = "${base}/analysis_input/Others.analysis"
    def code = "${params.src_dir}/r/genetics/static"
    run_pilot(file("${prefix}.bed",checkIfExists:true), file("${prefix}.bim",checkIfExists:true), file("${prefix}.fam",checkIfExists:true),
              file("${info}/Others_chrUn.variant_sets.tsv",checkIfExists:true), file("${base}/variant/Others.assoc.acount",checkIfExists:true),
              file("${base}/variant/Others.wgs_core.acount",checkIfExists:true), file("${base}/sample/wap_v2.pheno.tsv",checkIfExists:true),
              file("${base}/assoc/pca/A.wap.pca.eigenvec",checkIfExists:true), file("${code}/gene_association.R",checkIfExists:true),
              file("${code}/gene_bed_analysis.R",checkIfExists:true))
}
