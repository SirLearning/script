#!/usr/bin/env nextflow
// Independent bounded shards reuse each mapped BED gene matrix across all traits.
nextflow.enable.dsl=2

process gene_shard {
    tag "${sg} shard ${shard}"
    conda "${params.user_dir}/miniconda3/envs/stats_r"
    cpus 1
    memory '48 GB'
    maxForks 24
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/${params.analysis_scope == 'chrUn' ? 'supplement/chrUn/full_shards' : 'analysis_results/shards'}", mode: 'copy', overwrite: false
    input:
    tuple val(sg), val(shard), path(bed), path(bim), path(fam), path(sets), path(wap), path(wgs)
    path pheno
    path pca
    path gene_model
    path bed_model
    path exclude
    output:
    tuple val(sg), val(shard), path("${sg}.shard${shard}.{results.tsv,audit.tsv,expected.tsv,log,time.txt}"), emit: files
    script:
    def excludeArg = params.analysis_scope == 'abd' ? "'${exclude}'" : 'NULL'
    def excludeCheck = params.analysis_scope == 'abd' ? """test "\$(sha256sum ${exclude} | cut -d ' ' -f1)" = '${params.exclude_sha}'""" : ':'
    """
    set -euo pipefail
    test "\$(sha256sum ${gene_model} | cut -d ' ' -f1)" = '${params.gene_model_sha}'
    test "\$(sha256sum ${bed_model} | cut -d ' ' -f1)" = '${params.bed_model_sha}'
    ${excludeCheck}
    export R_LIBS_USER=${params.home_dir}/20stats.genome/26run_v1_1_exon_skat_setup/Rlib
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    /usr/bin/time -v -o ${sg}.shard${shard}.time.txt Rscript - > ${sg}.shard${shard}.log 2>&1 <<'RS'
    source('${gene_model}')
    source('${bed_model}')
    run_gene_bed('${sg}.analysis', '${sets}', '${wap}', '${wgs}', '${pheno}', '${pca}',
                 '${sg}.shard${shard}.results.tsv', '${sg}.shard${shard}.audit.tsv',
                 shard_index=${shard}, shard_count=${params.analysis_shards},
                 expected_path='${sg}.shard${shard}.expected.tsv', exclude_path=${excludeArg})
    RS
    """
}

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    if (!(params.analysis_scope in ['chrUn','abd'])) error 'Expected analysis_scope chrUn or abd'
    if (!params.analysis_shards || !(params.analysis_shards.toString().isInteger()) || params.analysis_shards.toInteger() < 1 || params.analysis_shards.toInteger() > 32) error 'analysis_shards must be 1..32'
    if (!params.gene_model_sha || !params.bed_model_sha) error 'Source hashes are required'
    if (params.analysis_scope == 'abd' && (!params.exclude_file || !params.exclude_sha)) error 'Primary analysis requires the ambiguous-codon exclusion and hash'
    def root = "${params.output_dir}/${params.job}"
    def base = "${root}/process/${params.mod}"
    def info = "${root}/stats/${params.mod}/info"
    def panels = params.analysis_scope == 'chrUn' ? ['Others'] : ['A','B','D']
    def jobs = panels.collectMany { sg ->
        def prefix = "${base}/analysis_input/${sg}.analysis"
        def setid = sg == 'Others' ? 'Others_chrUn' : sg
        (0..<params.analysis_shards.toInteger()).collect { shard ->
            tuple(sg, shard, file("${prefix}.bed",checkIfExists:true), file("${prefix}.bim",checkIfExists:true), file("${prefix}.fam",checkIfExists:true),
                  file("${info}/${setid}.variant_sets.tsv",checkIfExists:true), file("${base}/variant/${sg}.assoc.acount",checkIfExists:true), file("${base}/variant/${sg}.wgs_core.acount",checkIfExists:true))
        }
    }
    def exclude = params.analysis_scope == 'abd' ? file(params.exclude_file,checkIfExists:true) : file("${projectDir}/../../assets/NO_SITE_ANNO",checkIfExists:true)
    gene_shard(channel.fromList(jobs), file("${base}/sample/wap_v2.pheno.tsv",checkIfExists:true), file("${base}/assoc/pca/A.wap.pca.eigenvec",checkIfExists:true),
               file("${params.src_dir}/r/genetics/static/gene_association.R",checkIfExists:true), file("${params.src_dir}/r/genetics/static/gene_bed_analysis.R",checkIfExists:true), exclude)
}
