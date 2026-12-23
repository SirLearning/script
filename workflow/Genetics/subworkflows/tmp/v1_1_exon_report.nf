#!/usr/bin/env nextflow
// Publish an index of independently validated primary outputs.
nextflow.enable.dsl=2
process make_report {
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '4 GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/analysis_results/pooled", mode: 'copy', overwrite: false
    input:
    path summary
    path top
    path status
    path plots
    path code
    output:
    path 'abd.report.md'
    path 'abd.report.inputs.sha256'
    path 'abd.report.log'
    script:
    """
    set -euo pipefail
    test "\$(sha256sum ${code} | cut -d ' ' -f1)" = '${params.report_sha}'
    sha256sum ${summary} ${top} ${status} ${plots} ${code} > abd.report.inputs.sha256
    python - > abd.report.log 2>&1 <<'PY'
    import importlib.util
    spec = importlib.util.spec_from_file_location('gene_analysis_report', '${code}')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.write_gene_report('${summary}', '${top}', '${status}', '${plots}', 'abd.report.md', '${params.output_dir}/${params.job}/stats/${params.mod}/plots/abd')
    PY
    sha256sum -c abd.report.inputs.sha256
    """
}
workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon' || !params.report_sha) error 'Expected pinned test_plink/v1_1_exon report'
    def root = "${params.output_dir}/${params.job}/process/${params.mod}/analysis_results/pooled"
    def info = "${params.output_dir}/${params.job}/stats/${params.mod}/info"
    make_report(file("${root}/abd.pooled.summary.tsv",checkIfExists:true), file("${root}/abd.pooled.top10.tsv",checkIfExists:true),
                file("${root}/abd.pooled.status.tsv",checkIfExists:true), file("${info}/abd.plots.info.tsv",checkIfExists:true),
                file("${params.src_dir}/python/genetics/gwas/gene_analysis_report.py",checkIfExists:true))
}
