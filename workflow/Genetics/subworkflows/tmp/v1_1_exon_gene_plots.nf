#!/usr/bin/env nextflow
// Plot only complete validated shard families, with pinned input files.
nextflow.enable.dsl=2

process plot_validated {
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '32 GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots/${params.analysis_scope}", mode: 'copy', overwrite: false, pattern: '*.png'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', overwrite: false, pattern: '*.plots.info.tsv'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', overwrite: false, pattern: '*.plots.v2.log'
    input:
    path results
    path summaries
    path receipts
    path manifest
    path plot_module
    output:
    path '*.png'
    path '*.plots.info.tsv'
    path "${params.analysis_scope}.plots.v2.log"
    script:
    """
    set -euo pipefail
    test "\$(sha256sum ${manifest} | cut -d ' ' -f1)" = '${params.manifest_sha}'
    sha256sum -c ${manifest}
    for receipt in ${receipts.join(' ')}; do sha256sum -c "\$receipt"; done
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python - > ${params.analysis_scope}.plots.v2.log 2>&1 <<'PY'
    import importlib.util
    import os
    import sys
    results = '${results.join(' ')}'.split()
    summaries = '${summaries.join(' ')}'.split()
    receipts = '${receipts.join(' ')}'.split()
    manifest_entries = [line.rstrip().split(maxsplit=1)[1].lstrip('*') for line in open('${manifest}') if line.strip()]
    required = results + summaries + receipts + ['${plot_module}', '${params.src_dir}/python/infra/utils/graph.py', '${params.src_dir}/python/infra/utils/io.py']
    assert len(manifest_entries) == len(required) and {os.path.realpath(x) for x in manifest_entries} == {os.path.realpath(x) for x in required}, 'Manifest inventory mismatch'
    for receipt in receipts:
        panel = os.path.basename(receipt).split('.')[0]
        entries = [line.rstrip().split(maxsplit=1)[1].lstrip('*') for line in open(receipt) if line.strip()]
        expected = {os.path.basename(x) for x in results if os.path.basename(x).startswith(panel + '.')} | {panel + '.summary.tsv'}
        assert len(entries) == len(expected) and set(entries) == expected, ('Receipt inventory mismatch', panel)
    sys.path.insert(0, '${params.src_dir}/python')
    spec = importlib.util.spec_from_file_location('gene_shard_plot', '${plot_module}')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.plot_gene_shards(results, summaries, '.', '${params.analysis_scope}', shard_count=${params.analysis_shards})
    PY
    test "\$(sha256sum ${manifest} | cut -d ' ' -f1)" = '${params.manifest_sha}'
    sha256sum -c ${manifest}
    for receipt in ${receipts.join(' ')}; do sha256sum -c "\$receipt"; done
    """
}

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    if (!(params.analysis_scope in ['chrUn','abd'])) error 'Expected analysis_scope chrUn or abd'
    if (!params.analysis_shards || !(params.analysis_shards.toString().isInteger()) || params.analysis_shards.toInteger() < 1 || params.analysis_shards.toInteger() > 32) error 'analysis_shards must be 1..32'
    if (!params.plot_manifest || !params.manifest_sha) error 'A pinned input manifest and SHA are required'
    def base = "${params.output_dir}/${params.job}/process/${params.mod}"
    def root = params.analysis_scope == 'chrUn' ? "${base}/supplement/chrUn" : "${base}/analysis_results"
    def shard_dir = params.analysis_scope == 'chrUn' ? "${root}/full_shards" : "${root}/shards"
    def panels = params.analysis_scope == 'chrUn' ? ['Others'] : ['A','B','D']
    def results = panels.collectMany { sg -> (0..<params.analysis_shards.toInteger()).collect { i -> file("${shard_dir}/${sg}.shard${i}.results.tsv",checkIfExists:true) } }
    def summaries = panels.collect { sg -> file("${root}/validated_v2/${sg}.summary.tsv",checkIfExists:true) }
    def receipts = panels.collect { sg -> file("${root}/validated_v2/${sg}.receipt.sha256",checkIfExists:true) }
    plot_validated(results, summaries, receipts, file(params.plot_manifest,checkIfExists:true), file("${params.src_dir}/python/genetics/gwas/gene_shard_plot.py",checkIfExists:true))
}
