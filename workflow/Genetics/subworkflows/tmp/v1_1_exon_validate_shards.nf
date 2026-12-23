#!/usr/bin/env nextflow
// Independently validate shard coverage and produce panel-level summaries.
nextflow.enable.dsl=2

process validate_panel {
    tag "$sg"
    conda "${params.user_dir}/miniconda3/envs/stats_r"
    cpus 1
    memory '48 GB'
    maxForks 3
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/${params.analysis_scope == 'chrUn' ? 'supplement/chrUn/validated_v2' : 'analysis_results/validated_v2'}", mode: 'copy', overwrite: false
    input:
    tuple val(sg), path(results), path(expected), path(audits), path(sets), path(wap), path(wgs), path(fam)
    path pheno
    path pca
    path validator
    path exclude
    output:
    path "${sg}.summary.tsv"
    path "${sg}.status.tsv"
    path "${sg}.validation.log"
    path "${sg}.receipt.sha256"
    path "${sg}.validation.inputs.sha256"
    script:
    def excludeArg = params.analysis_scope == 'abd' ? "'${exclude}'" : 'NULL'
    def auditArg = params.analysis_scope == 'abd' ? "c('${audits.join("','")}')" : 'NULL'
    def excludeCheck = params.analysis_scope == 'abd' ? """test "\$(sha256sum ${exclude} | cut -d ' ' -f1)" = '${params.exclude_sha}'""" : ':'
    """
    set -euo pipefail
    test "\$(sha256sum ${validator} | cut -d ' ' -f1)" = '${params.validator_sha}'
    ${excludeCheck}
    sha256sum ${results.join(' ')} ${expected.join(' ')} ${audits.join(' ')} ${sets} ${wap} ${wgs} ${fam} ${pheno} ${pca} ${validator} ${exclude} > ${sg}.validation.inputs.sha256
    export R_LIBS_USER=${params.home_dir}/20stats.genome/26run_v1_1_exon_skat_setup/Rlib
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    Rscript - > ${sg}.validation.log 2>&1 <<'RS'
    source('${validator}')
    validate_gene_shards(c('${results.join("','")}'), c('${expected.join("','")}'),
        '${sets}', '${wap}', '${wgs}', '${fam}', '${pheno}', '${pca}',
        '${sg}.summary.tsv', '${sg}.status.tsv', exclude_path=${excludeArg}, audit_files=${auditArg})
    RS
    sha256sum -c ${sg}.validation.inputs.sha256
    sha256sum ${results.join(' ')} ${sg}.summary.tsv > ${sg}.receipt.sha256
    """
}

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    if (!(params.analysis_scope in ['chrUn','abd'])) error 'Expected analysis_scope chrUn or abd'
    if (!params.analysis_shards || !(params.analysis_shards.toString().isInteger()) || params.analysis_shards.toInteger() < 1 || params.analysis_shards.toInteger() > 32) error 'analysis_shards must be 1..32'
    if (!params.validator_sha) error 'Validator hash is required'
    if (params.analysis_scope == 'abd' && (!params.exclude_file || !params.exclude_sha)) error 'Primary validation requires the ambiguous-codon exclusion and hash'
    def root = "${params.output_dir}/${params.job}"
    def base = "${root}/process/${params.mod}"
    def info = "${root}/stats/${params.mod}/info"
    def shard_dir = "${base}/${params.analysis_scope == 'chrUn' ? 'supplement/chrUn/full_shards' : 'analysis_results/shards'}"
    def panels = params.analysis_scope == 'chrUn' ? ['Others'] : ['A','B','D']
    def jobs = panels.collect { sg ->
        def setid = sg == 'Others' ? 'Others_chrUn' : sg
        def shards = (0..<params.analysis_shards.toInteger()).toList()
        tuple(sg, shards.collect { file("${shard_dir}/${sg}.shard${it}.results.tsv",checkIfExists:true) },
              shards.collect { file("${shard_dir}/${sg}.shard${it}.expected.tsv",checkIfExists:true) },
              shards.collect { file("${shard_dir}/${sg}.shard${it}.audit.tsv",checkIfExists:true) },
              file("${info}/${setid}.variant_sets.tsv",checkIfExists:true), file("${base}/variant/${sg}.assoc.acount",checkIfExists:true),
              file("${base}/variant/${sg}.wgs_core.acount",checkIfExists:true), file("${base}/analysis_input/${sg}.analysis.fam",checkIfExists:true))
    }
    def exclude = params.analysis_scope == 'abd' ? file(params.exclude_file,checkIfExists:true) : file("${projectDir}/../../assets/NO_SITE_ANNO",checkIfExists:true)
    validate_panel(channel.fromList(jobs), file("${base}/sample/wap_v2.pheno.tsv",checkIfExists:true), file("${base}/assoc/pca/A.wap.pca.eigenvec",checkIfExists:true),
                   file("${params.src_dir}/r/genetics/static/validate_gene_shards.R",checkIfExists:true), exclude)
}
