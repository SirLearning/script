#!/usr/bin/env nextflow
// Pool only receipt-validated complete A/B/D result families.
nextflow.enable.dsl=2
process pool_validated {
    conda "${params.user_dir}/miniconda3/envs/stats_r"
    cpus 1
    memory '48 GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/analysis_results/pooled", mode: 'copy', overwrite: false
    input:
    path results
    path summaries
    path receipts
    path pool_code
    output:
    path 'abd.pooled.summary.tsv'
    path 'abd.pooled.top10.tsv'
    path 'abd.pooled.status.tsv'
    path 'abd.pooled.inputs.sha256'
    path 'abd.pooled.log'
    script:
    """
    set -euo pipefail
    test "\$(sha256sum ${pool_code} | cut -d ' ' -f1)" = '${params.pool_sha}'
    sha256sum ${results.join(' ')} ${summaries.join(' ')} ${receipts.join(' ')} ${pool_code} > abd.pooled.inputs.sha256
    for receipt in ${receipts.join(' ')}; do sha256sum -c "\$receipt"; done
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    Rscript - > abd.pooled.log 2>&1 <<'RS'
    source('${pool_code}')
    result_paths <- c('${results.join("','")}')
    for (receipt in c('${receipts.join("','")}')) {
        panel <- sub('[.].*','',basename(receipt))
        entries <- sub('^[0-9a-f]+[[:space:]]+[*]?','',readLines(receipt))
        expected <- c(basename(result_paths)[startsWith(basename(result_paths),paste0(panel,'.'))],paste0(panel,'.summary.tsv'))
        if (length(entries)!=length(expected) || !setequal(entries,expected)) stop('Receipt inventory mismatch')
    }
    pool_gene_shards(result_paths,c('${summaries.join("','")}'),'.',${params.analysis_shards})
    RS
    sha256sum -c abd.pooled.inputs.sha256
    for receipt in ${receipts.join(' ')}; do sha256sum -c "\$receipt"; done
    """
}
workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    if (!params.analysis_shards || !params.analysis_shards.toString().isInteger() || params.analysis_shards.toInteger()<1 || params.analysis_shards.toInteger()>32 || !params.pool_sha) error 'A shard count and source SHA are required'
    def root = "${params.output_dir}/${params.job}/process/${params.mod}/analysis_results"
    def panels = ['A','B','D']
    def results = panels.collectMany { sg -> (0..<params.analysis_shards.toInteger()).collect { i -> file("${root}/shards/${sg}.shard${i}.results.tsv",checkIfExists:true) } }
    def summaries = panels.collect { sg -> file("${root}/validated_v2/${sg}.summary.tsv",checkIfExists:true) }
    def receipts = panels.collect { sg -> file("${root}/validated_v2/${sg}.receipt.sha256",checkIfExists:true) }
    pool_validated(results,summaries,receipts,file("${params.src_dir}/r/genetics/static/pool_gene_shards.R",checkIfExists:true))
}
