#!/usr/bin/env nextflow
// WAP66/WAP21 v2: the same 21-trait Burden/SKAT baseline plus LMM.
//
//   results/before  baseline gene shards from run_gene_bed
//   results/after   LMM gene shards from run_lmm_bed
//   results/null    one shared genomic-kinship REML null (TSV + RDS)
//
// The approved first-annotation-loss and merged-sample-mean corrections are
// supplied by the staged phenotype and variant-set inputs.  This entry calls
// the same R writers as v1_1_exon_gene_shards.nf and v1_1_exon_abd_lmm.nf and
// validates the non-R preconditions before any task can publish.  --output_dir
// is used only to read the immutable A/B/D allele-count tables; no publishDir
// below points into it.
//
// Run resource caps are intentionally absent.  Supply a separate -c launch
// config with the combined executor cpus/memory cap (both shard processes run
// in this one workflow); each task is one CPU and one R thread.
nextflow.enable.dsl=2

params.analysis_shards = 32

def requireFile(String label, String path) {
    def target = file(path)
    if (!target.exists() || !target.isFile()) {
        throw new IllegalArgumentException("${label} not found: ${path}")
    }
    return target
}

def checkFreshDir(String label, String path) {
    def dir = new File(path)
    if (dir.exists()) {
        if (!dir.isDirectory()) {
            throw new IllegalArgumentException("${label} exists and is not a directory: ${path}")
        }
        def contents = dir.listFiles()
        if (contents != null && contents.length > 0) {
            throw new IllegalArgumentException("${label} must be a fresh empty destination: ${path}")
        }
    }
}

def refuseExisting(String label, String path) {
    if (new File(path).exists()) {
        throw new IllegalArgumentException("Refusing to overwrite existing ${label}: ${path}")
    }
}

process gene_shard {
    tag "${sg} shard ${shard}"
    conda "${params.user_dir}/miniconda3/envs/stats_r"
    cpus 1
    memory '20 GB'
    errorStrategy 'terminate'
    publishDir "${params.run_root}/results/before", mode: 'copy', overwrite: false

    input:
    tuple val(sg), val(shard), path(bed), path(bim), path(fam), path(sets), path(wap), path(wgs)
    path pheno
    path pca
    path gene_model
    path bed_model
    path exclude
    val exclude_sha

    output:
    tuple val(sg), val(shard), path("${sg}.shard${shard}.{results.tsv,audit.tsv,expected.tsv,log,time.txt}"), emit: files

    script:
    """
    set -euo pipefail
    test "\$(sha256sum ${exclude} | cut -d ' ' -f1)" = '${exclude_sha}'
    export R_LIBS_USER=${params.home_dir}/20stats.genome/26run_v1_1_exon_skat_setup/Rlib
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    /usr/bin/time -v -o ${sg}.shard${shard}.time.txt Rscript - > ${sg}.shard${shard}.log 2>&1 <<'RS'
    source('${gene_model}')
    source('${bed_model}')
    run_gene_bed('${sg}.analysis', '${sets}', '${wap}', '${wgs}', '${pheno}', '${pca}',
                 '${sg}.shard${shard}.results.tsv', '${sg}.shard${shard}.audit.tsv',
                 shard_index=${shard}, shard_count=${params.analysis_shards},
                 expected_path='${sg}.shard${shard}.expected.tsv', exclude_path='${exclude}')
    RS
    """
}

process lmm_null {
    tag 'LMM null REML'
    conda "${params.user_dir}/miniconda3/envs/stats_r"
    cpus 1
    memory '16 GB'
    errorStrategy 'terminate'
    publishDir "${params.run_root}/results/null", mode: 'copy', overwrite: false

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
    test "\$(basename ${k_file})" = 'wap.grm.matrix.tsv'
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
    errorStrategy 'terminate'
    publishDir "${params.run_root}/results/after", mode: 'copy', overwrite: false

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
    if (!params.run_root) error '--run_root is required'
    if (!params.pheno_file) error '--pheno_file is required'
    if (!params.output_dir) error '--output_dir is required'
    if (!params.src_dir) error '--src_dir is required'
    if (!params.home_dir) error '--home_dir is required'
    if (!params.user_dir) error '--user_dir is required'
    if (!params.lmm_expected_k_sha256) error '--lmm_expected_k_sha256 is required'

    def absolute_params = [
        run_root: params.run_root,
        pheno_file: params.pheno_file,
        output_dir: params.output_dir,
        src_dir: params.src_dir,
        home_dir: params.home_dir,
        user_dir: params.user_dir
    ]
    absolute_params.each { key, value ->
        if (!new File(value.toString()).isAbsolute()) {
            error "--${key} must be an absolute path: ${value}"
        }
    }

    def expected_k_sha256 = params.lmm_expected_k_sha256.toString().trim().toLowerCase()
    if (!(expected_k_sha256 ==~ /[0-9a-f]{64}/)) {
        error '--lmm_expected_k_sha256 must be a 64-character SHA-256 hex digest'
    }
    if (!params.analysis_shards || !params.analysis_shards.toString().trim().isInteger()) {
        error '--analysis_shards must be an integer'
    }
    def shard_count = params.analysis_shards.toInteger()
    if (shard_count < 1 || shard_count > 32) error '--analysis_shards must be 1..32'

    def root = params.run_root.toString()
    def output_base = params.output_dir.toString()
    def home_base = params.home_dir.toString()
    def src_base = params.src_dir.toString()
    def user_base = params.user_dir.toString()

    def run_root_dir = file(root)
    if (!run_root_dir.exists() || !run_root_dir.isDirectory()) {
        error "run_root is not an existing directory: ${root}"
    }
    if (!new File(output_base).isDirectory()) {
        error "--output_dir is not an existing directory: ${output_base}"
    }
    if (!new File("${home_base}/20stats.genome/26run_v1_1_exon_skat_setup/Rlib").isDirectory()) {
        error 'The 26run_v1_1_exon_skat_setup Rlib is missing'
    }
    if (!new File("${user_base}/miniconda3/envs/stats_r").isDirectory()) {
        error 'The stats_r conda environment is missing'
    }

    def exclude_file_path = params.exclude_file ?
        params.exclude_file.toString() :
        "${home_base}/20stats.genome/46run_v1_1_exon_vep_qc/N_codon_rows.tsv"
    if (!new File(exclude_file_path).isAbsolute()) {
        error "--exclude_file must be an absolute path: ${exclude_file_path}"
    }
    def exclude_sha = (params.exclude_sha ?: '30de42acca23f2e42a03b6782a9ac9b3b5e30d457f6adcdc1fdba77a8390cefb').toString().trim().toLowerCase()
    if (!(exclude_sha ==~ /[0-9a-f]{64}/)) {
        error '--exclude_sha must be a 64-character SHA-256 hex digest'
    }

    def pheno = requireFile('phenotype file', params.pheno_file.toString())
    def pca = requireFile('PCA eigenvec', "${root}/genotypes/A.wap.pca.eigenvec")
    def k_file = requireFile('kinship matrix', "${root}/grm/wap.grm.matrix.tsv")
    if (k_file.name != 'wap.grm.matrix.tsv') {
        error "Kinship input must be named wap.grm.matrix.tsv (received ${k_file.name})"
    }
    def a_fam = requireFile('A panel fam for the LMM null', "${root}/genotypes/A.analysis.fam")
    def exclude = requireFile('ambiguous-codon exclusion file', exclude_file_path)
    def gene_assoc = requireFile('gene_association.R', "${src_base}/r/genetics/static/gene_association.R")
    def gene_bed = requireFile('gene_bed_analysis.R', "${src_base}/r/genetics/static/gene_bed_analysis.R")
    def lmm_assoc = requireFile('lmm_association.R', "${src_base}/r/genetics/static/lmm_association.R")
    def lmm_bed = requireFile('lmm_bed_analysis.R', "${src_base}/r/genetics/static/lmm_bed_analysis.R")
    def lmm_null_code = requireFile('lmm_null.R', "${src_base}/r/genetics/static/lmm_null.R")

    def before_dir = "${root}/results/before"
    def after_dir = "${root}/results/after"
    def null_dir = "${root}/results/null"
    checkFreshDir('results/before', before_dir)
    checkFreshDir('results/after', after_dir)
    checkFreshDir('results/null', null_dir)
    refuseExisting('LMM null table', "${null_dir}/abd.lmm.null.tsv")
    refuseExisting('LMM null RDS', "${null_dir}/abd.lmm.null.rds")

    def before_jobs = []
    def lmm_jobs = []
    ['A', 'B', 'D'].each { panel ->
        def prefix = "${root}/genotypes/${panel}.analysis"
        def bed = requireFile("${panel} panel BED", "${prefix}.bed")
        def bim = requireFile("${panel} panel BIM", "${prefix}.bim")
        def fam = requireFile("${panel} panel FAM", "${prefix}.fam")
        def sets = requireFile("${panel} variant sets", "${root}/sets/${panel}.variant_sets.tsv")
        def wap = requireFile("${panel} WAP allele counts", "${output_base}/test_plink/process/v1_1_exon/variant/${panel}.assoc.acount")
        def wgs = requireFile("${panel} WGS allele counts", "${output_base}/test_plink/process/v1_1_exon/variant/${panel}.wgs_core.acount")
        (0..<shard_count).each { shard ->
            before_jobs << tuple(panel, shard, bed, bim, fam, sets, wap, wgs)
            lmm_jobs << tuple(panel, shard, shard_count, bed, bim, fam, sets, wap, wgs,
                              exclude, pheno, pca, lmm_assoc, lmm_bed, exclude_sha)
            refuseExisting("baseline shard output", "${before_dir}/${panel}.shard${shard}.results.tsv")
            refuseExisting("baseline shard audit", "${before_dir}/${panel}.shard${shard}.audit.tsv")
            refuseExisting("baseline shard expected members", "${before_dir}/${panel}.shard${shard}.expected.tsv")
            refuseExisting("baseline shard log", "${before_dir}/${panel}.shard${shard}.log")
            refuseExisting("baseline shard timing", "${before_dir}/${panel}.shard${shard}.time.txt")
            refuseExisting("LMM shard results", "${after_dir}/${panel}.shard${shard}.lmm.results.tsv")
            refuseExisting("LMM shard audit", "${after_dir}/${panel}.shard${shard}.lmm.audit.tsv")
        }
    }

    // The null process runs once; its RDS is broadcast to all LMM shards.
    def null_ch = lmm_null(k_file, expected_k_sha256, a_fam, pheno, pca, lmm_assoc, lmm_null_code)
    def null_rds_ch = null_ch.map { _tsv, rds -> rds }
    gene_shard(Channel.fromList(before_jobs), pheno, pca, gene_assoc, gene_bed, exclude, exclude_sha)
    def shard_ch = Channel.fromList(lmm_jobs).combine(null_rds_ch).map {
        panel, shard, shard_count_job, bed, bim, fam, sets, wap, wgs,
        exclude_job, pheno_job, pca_job, lmm_assoc_job, lmm_bed_job,
        exclude_sha_job, null_rds ->
            tuple(panel, shard, shard_count_job, bed, bim, fam, sets, wap, wgs,
                  exclude_job, pheno_job, pca_job, lmm_assoc_job, lmm_bed_job,
                  exclude_sha_job, null_rds)
    }
    lmm_shard(shard_ch)
}
