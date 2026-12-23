#!/usr/bin/env nextflow
// Compare baseline shards with kinship-LMM shards and publish an offline report.
// Pilot and production runs must use separate, fresh --lmm_report_subdir values.
// The null TSV's K/fam/phenotype/PCA SHA-256 fields are validated against the
// staged K input (--lmm_k_file) and the prior-52 source files (defaults below,
// overridable with --lmm_hash_fam_file / --lmm_hash_phenotype_file /
// --lmm_hash_pca_file, or the shared --lmm_pheno / --lmm_pca overrides).
nextflow.enable.dsl=2

process lmm_inflation_report {
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '16 GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/analysis_results/${params.lmm_report_subdir}", mode: 'copy', overwrite: false
    input:
    path before_shards
    path lmm_shards
    path before_summary
    path lmm_null
    path hash_k_file
    path hash_fam_file
    path hash_phenotype_file
    path hash_pca_file
    path report_code
    output:
    path 'abd.lmm.inflation.report.html'
    path 'abd.lmm.inflation.summary.tsv'
    path 'abd.lmm.inflation.inputs.sha256'
    path 'abd.lmm.inflation.log'
    script:
    """
    set -euo pipefail
    test "\$(sha256sum ${report_code} | cut -d ' ' -f1)" = '${params.lmm_report_sha}'
    sha256sum ${before_shards.join(' ')} ${lmm_shards.join(' ')} ${before_summary} ${lmm_null} ${hash_k_file} ${hash_fam_file} ${hash_phenotype_file} ${hash_pca_file} ${report_code} > abd.lmm.inflation.inputs.sha256
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 POLARS_MAX_THREADS=1
    python - > abd.lmm.inflation.log 2>&1 <<'PY'
    import importlib.util

    spec = importlib.util.spec_from_file_location('v1_1_exon_lmm_inflation_report', '${report_code}')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    before = '${before_shards.join(" ")}'.split()
    after = '${lmm_shards.join(" ")}'.split()
    code = module.main([
        '--before-results', *before,
        '--after-results', *after,
        '--before-summary', '${before_summary}',
        '--null', '${lmm_null}',
        '--hash-k-file', '${hash_k_file}',
        '--hash-fam-file', '${hash_fam_file}',
        '--hash-phenotype-file', '${hash_phenotype_file}',
        '--hash-pca-file', '${hash_pca_file}',
        '--output-html', 'abd.lmm.inflation.report.html',
        '--output-summary', 'abd.lmm.inflation.summary.tsv',
    ])
    if code:
        raise SystemExit(code)
    PY
    sha256sum -c abd.lmm.inflation.inputs.sha256
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod || !params.user_dir || !params.src_dir) {
        error 'lmm_inflation_report: --output_dir, --job, --mod, --user_dir and --src_dir are required'
    }
    if (params.mod != 'v1_1_exon') error 'lmm_inflation_report: expected --mod v1_1_exon'
    if (!params.lmm_results_glob || !params.before_summary || !params.lmm_null ||
        !params.lmm_k_file || !params.lmm_report_sha || !params.lmm_report_subdir) {
        error 'lmm_inflation_report: --lmm_results_glob, --before_summary, --lmm_null, --lmm_k_file, --lmm_report_sha and --lmm_report_subdir are required'
    }
    if (!(params.lmm_report_subdir ==~ /abd\.lmm\.inflation\.[A-Za-z0-9][A-Za-z0-9._-]*/)) {
        error 'lmm_inflation_report: --lmm_report_subdir must be a fresh name such as abd.lmm.inflation.pilot or abd.lmm.inflation.production'
    }
    def destination = "${params.output_dir}/${params.job}/process/${params.mod}/analysis_results/${params.lmm_report_subdir}"
    if (java.nio.file.Files.exists(java.nio.file.Paths.get(destination))) {
        error "lmm_inflation_report: destination already exists and must be fresh: ${destination}"
    }
    def before_glob = params.before_results_glob ?: "${params.output_dir}/${params.job}/process/${params.mod}/analysis_results/shards/[ABD].shard*.results.tsv"
    def base = "${params.output_dir}/${params.job}/process/${params.mod}"
    def hash_fam = params.lmm_hash_fam_file ?: "${base}/analysis_input/A.analysis.fam"
    def hash_pheno = params.lmm_hash_phenotype_file ?: (params.lmm_pheno ?: "${base}/sample/wap_v2.pheno.tsv")
    def hash_pca = params.lmm_hash_pca_file ?: (params.lmm_pca ?: "${base}/assoc/pca/A.wap.pca.eigenvec")

    def before_ch = Channel.fromPath(before_glob, checkIfExists: true)
        .filter { !it.name.contains('.lmm.') }
        .collect()
    def lmm_ch = Channel.fromPath(params.lmm_results_glob, checkIfExists: true).collect()
    lmm_inflation_report(
        before_ch,
        lmm_ch,
        Channel.value(file(params.before_summary, checkIfExists: true)),
        Channel.value(file(params.lmm_null, checkIfExists: true)),
        Channel.value(file(params.lmm_k_file, checkIfExists: true)),
        Channel.value(file(hash_fam, checkIfExists: true)),
        Channel.value(file(hash_pheno, checkIfExists: true)),
        Channel.value(file(hash_pca, checkIfExists: true)),
        Channel.value(file("${params.src_dir}/../scripts/v1_1_exon_lmm_inflation_report.py", checkIfExists: true)),
    )
}
