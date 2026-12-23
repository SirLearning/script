#!/usr/bin/env nextflow
// LMM gene scan for the v1.1 exon A/B/D panels and both 52run masks.
//
// One genomic K is used to fit one REML null per trait.  That null is shared
// by every selected panel and shard.  The panel/mask variant selection and
// mean imputation are intentionally the same as 52run; this workflow is a new
// association layer and does not modify the 52run R scripts or outputs.
//
// The two publication destinations are deliberately required so a pilot and
// the production run cannot accidentally write into the 52run directories.
// Both must be fresh empty destinations (or not yet exist), and the expected
// output files must be absent.
//
// Production K is exclusively the K-team grm.py matrix TSV:
//   <output_dir>/<job>/process/<mod>/grm/wap.grm.matrix.tsv
// (for this run, .../process/v1_1_exon/grm/wap.grm.matrix.tsv).  The TSV has
// header IID followed by the 1,993 sample IDs and IID first-column rows, written
// at single precision (%.7g).  --lmm_k_file must name exactly
// wap.grm.matrix.tsv; RDS, PLINK2/GCTA binary, prefixes and directories are not
// accepted by the production wrapper.  The loader verifies dimensions, unique
// IDs, ID-set equality, finiteness, symmetry and PSD with a 1e-5 tolerance, then
// reorders to BED fam order.
//
// --lmm_expected_k_sha256 is required.  The K manager supplies the exact
// wap.grm.matrix.tsv entry from wap.grm.sha256; the value is passed into
// run_lmm_null and the run fails if the matrix digest does not match.
//
// The H-team report consumes ${params.lmm_results_dir}/*.lmm.results.tsv and
// ${params.lmm_null_dir}/abd.lmm.null.tsv.
//
// Launch is handled by the K manager, for example from the next legal
// 20stats.genome run directory:
//   nextflow run .../v1_1_exon_abd_lmm.nf \
//     -c workflow/Genetics/nextflow.config \
//     --job test_plink --mod v1_1_exon \
//     --home_dir /data/home/tusr1/01projects/vmap4 \
//     --user_dir /data/home/tusr1 \
//     --src_dir /data/home/tusr1/git/script/src \
//     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
//     --lmm_k_file /path/to/process/v1_1_exon/grm/wap.grm.matrix.tsv \
//     --lmm_expected_k_sha256 <wap.grm.matrix.tsv entry from wap.grm.sha256> \
//     --lmm_results_dir /data1/.../test_plink/process/v1_1_exon/analysis_results/lmm_abd_pilot \
//     --lmm_null_dir /data1/.../test_plink/stats/v1_1_exon/info/lmm_abd_pilot \
//     --analysis_shards 24 \
//     --lmm_panels A,B,D
// For a smaller pilot add --lmm_shard_indices 0 (comma-separated; optional).
nextflow.enable.dsl=2

process lmm_null {
    tag 'LMM null REML'
    conda "${params.user_dir}/miniconda3/envs/stats_r"
    cpus 1
    memory '16 GB'
    maxForks 1
    errorStrategy 'terminate'
    publishDir "${params.lmm_null_dir}", mode: 'copy', overwrite: false
    input:
    path k_file
    val k_expected_sha256
    path fam
    path pheno
    path pca
    path lmm_assoc
    path lmm_null_code
    output:
    tuple path('abd.lmm.null.tsv'), path('abd.lmm.null.rds'), emit: files
    script:
    """
    set -euo pipefail
    export R_LIBS_USER=${params.home_dir}/20stats.genome/26run_v1_1_exon_skat_setup/Rlib
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    Rscript - <<'RS'
    source('${lmm_assoc}')
    source('${lmm_null_code}')
    run_lmm_null('${k_file}', '${fam}', '${pheno}', '${pca}',
                 'abd.lmm.null.tsv', 'abd.lmm.null.rds',
                 expected_k_sha256 = '${k_expected_sha256}')
    RS
    """
}

process lmm_shard {
    tag "${panel} shard ${shard}"
    conda "${params.user_dir}/miniconda3/envs/stats_r"
    cpus 1
    memory '20 GB'
    maxForks 24
    errorStrategy 'terminate'
    publishDir "${params.lmm_results_dir}", mode: 'copy', overwrite: false
    input:
    tuple val(panel), val(shard), val(shard_count),
          path(bed), path(bim), path(fam), path(sets), path(wap), path(wgs),
          path(exclude), path(pheno), path(pca),
          path(lmm_assoc), path(lmm_bed), val(exclude_sha), path(null_rds)
    output:
    tuple val(panel), val(shard), path("${panel}.shard${shard}.lmm.results.tsv"), path("${panel}.shard${shard}.lmm.audit.tsv")
    script:
    """
    set -euo pipefail
    export R_LIBS_USER=${params.home_dir}/20stats.genome/26run_v1_1_exon_skat_setup/Rlib
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    Rscript - <<'RS'
    source('${lmm_assoc}')
    source('${lmm_bed}')
    run_lmm_bed(
        bed_path='${bed}',
        bim_path='${bim}',
        fam_path='${fam}',
        sets_path='${sets}',
        wap_counts_path='${wap}',
        wgs_counts_path='${wgs}',
        phenotype_path='${pheno}',
        pca_path='${pca}',
        null_rds_path='${null_rds}',
        output_path='${panel}.shard${shard}.lmm.results.tsv',
        audit_path='${panel}.shard${shard}.lmm.audit.tsv',
        exclude_path='${exclude}',
        exclude_sha='${exclude_sha}',
        panel='${panel}',
        shard_index=${shard},
        shard_count=${shard_count}
    )
    RS
    """
}

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') {
        error 'Expected test_plink/v1_1_exon'
    }
    if (!params.output_dir || !params.home_dir || !params.user_dir || !params.src_dir) {
        error 'output_dir, home_dir, user_dir and src_dir are required'
    }
    if (!params.lmm_k_file) error '--lmm_k_file is required (wap.grm.matrix.tsv)'
    if (!params.lmm_expected_k_sha256) {
        error '--lmm_expected_k_sha256 is required from wap.grm.sha256'
    }
    def expected_k_sha256 = params.lmm_expected_k_sha256.toString().trim().toLowerCase()
    if (!(expected_k_sha256 ==~ /[0-9a-f]{64}/)) {
        error '--lmm_expected_k_sha256 must be a 64-character SHA-256 hex digest'
    }
    if (!params.lmm_results_dir || !params.lmm_null_dir) {
        error '--lmm_results_dir and --lmm_null_dir are required fresh destinations'
    }

    def shard_count = 24
    if (params.analysis_shards != null) {
        if (!params.analysis_shards.toString().isInteger()) {
            error 'analysis_shards must be an integer'
        }
        shard_count = params.analysis_shards.toInteger()
    }
    if (shard_count < 1 || shard_count > 32) error 'analysis_shards must be 1..32'

    def panels = (params.lmm_panels ?: 'A,B,D').toString().split(',').collect { it.trim() }.findAll { it }
    if (!panels || panels.any { !(it in ['A', 'B', 'D']) } || panels.toSet().size() != panels.size()) {
        error 'lmm_panels must be a non-empty, unique subset of A,B,D'
    }

    def shard_indices = (0..<shard_count).toList()
    if (params.lmm_shard_indices != null) {
        def tokens = params.lmm_shard_indices.toString().split(',').collect { it.trim() }.findAll { it }
        if (!tokens || tokens.any { !it.isInteger() }) {
            error 'lmm_shard_indices must be a comma-separated integer list'
        }
        shard_indices = tokens.collect { it.toInteger() }
        if (shard_indices.any { it < 0 || it >= shard_count } ||
            shard_indices.toSet().size() != shard_indices.size()) {
            error 'lmm_shard_indices must be unique indices in 0..analysis_shards-1'
        }
    }

    def check_fresh_directory = { label, path ->
        def dir = new File(path.toString())
        if (dir.exists()) {
            if (!dir.isDirectory()) error "${label} exists and is not a directory: ${path}"
            def contents = dir.listFiles()
            if (contents != null && contents.length > 0) {
                error "${label} must be a fresh empty destination: ${path}"
            }
        }
    }
    check_fresh_directory('lmm_null_dir', params.lmm_null_dir)
    check_fresh_directory('lmm_results_dir', params.lmm_results_dir)

    def root = "${params.output_dir}/${params.job}"
    def base = "${root}/process/${params.mod}"
    def info = "${root}/stats/${params.mod}/info"
    def pheno_path = params.lmm_pheno ? params.lmm_pheno.toString() :
        "${base}/sample/wap_v2.pheno.tsv"
    def pca_path = params.lmm_pca ? params.lmm_pca.toString() :
        "${base}/assoc/pca/A.wap.pca.eigenvec"
    def exclude_path = params.lmm_exclude_file ?
        params.lmm_exclude_file.toString() :
        "${params.home_dir}/20stats.genome/46run_v1_1_exon_vep_qc/N_codon_rows.tsv"
    def exclude_sha = params.lmm_exclude_sha ?
        params.lmm_exclude_sha.toString() :
        '30de42acca23f2e42a03b6782a9ac9b3b5e30d457f6adcdc1fdba77a8390cefb'
    def pheno = file(pheno_path, checkIfExists: true)
    def pca = file(pca_path, checkIfExists: true)
    def exclude = file(exclude_path, checkIfExists: true)

    // Production K is only the K-team matrix TSV; no binary/prefix/RDS fallback.
    def k_raw = params.lmm_k_file.toString()
    def k_file = file(k_raw)
    if (!k_file.isFile()) {
        error "lmm_k_file not found: ${k_raw}"
    }
    if (k_file.name != 'wap.grm.matrix.tsv') {
        error "Production K input must be wap.grm.matrix.tsv (received ${k_file.name})"
    }

    def jobs = []
    panels.each { panel ->
        def prefix = "${base}/analysis_input/${panel}.analysis"
        def sets = file("${info}/${panel}.variant_sets.tsv", checkIfExists: true)
        def wap = file("${base}/variant/${panel}.assoc.acount", checkIfExists: true)
        def wgs = file("${base}/variant/${panel}.wgs_core.acount", checkIfExists: true)
        def bed = file("${prefix}.bed", checkIfExists: true)
        def bim = file("${prefix}.bim", checkIfExists: true)
        def fam = file("${prefix}.fam", checkIfExists: true)
        shard_indices.each { shard ->
            def result_path = file("${params.lmm_results_dir}/${panel}.shard${shard}.lmm.results.tsv")
            def audit_path = file("${params.lmm_results_dir}/${panel}.shard${shard}.lmm.audit.tsv")
            if (result_path.exists() || audit_path.exists()) {
                error "Refusing to overwrite existing LMM shard output: ${panel} shard ${shard}"
            }
            jobs << tuple(
                panel, shard, shard_count,
                bed, bim, fam, sets, wap, wgs,
                exclude, pheno, pca,
                file("${params.src_dir}/r/genetics/static/lmm_association.R", checkIfExists: true),
                file("${params.src_dir}/r/genetics/static/lmm_bed_analysis.R", checkIfExists: true),
                exclude_sha
            )
        }
    }

    def null_tsv_path = file("${params.lmm_null_dir}/abd.lmm.null.tsv")
    def null_rds_path = file("${params.lmm_null_dir}/abd.lmm.null.rds")
    if (null_tsv_path.exists() || null_rds_path.exists()) {
        error 'Refusing to overwrite existing LMM null output'
    }

    // The null process runs once; its RDS is broadcast to every shard.  The
    // null process does not receive any BED panel or variant mask metadata.
    def null_ch = lmm_null(
        k_file,
        expected_k_sha256,
        file("${base}/analysis_input/A.analysis.fam", checkIfExists: true),
        pheno, pca,
        file("${params.src_dir}/r/genetics/static/lmm_association.R", checkIfExists: true),
        file("${params.src_dir}/r/genetics/static/lmm_null.R", checkIfExists: true)
    )
    def null_rds_ch = null_ch.map { tsv, rds -> rds }
    def shard_ch = Channel.fromList(jobs).combine(null_rds_ch).map {
        panel, shard, shard_count_job, bed, bim, fam, sets, wap, wgs,
        exclude_job, pheno_job, pca_job, lmm_assoc_job, lmm_bed_job,
        exclude_sha_job, null_rds ->
            tuple(panel, shard, shard_count_job, bed, bim, fam, sets, wap, wgs,
                  exclude_job, pheno_job, pca_job, lmm_assoc_job, lmm_bed_job,
                  exclude_sha_job, null_rds)
    }
    lmm_shard(shard_ch)
}
