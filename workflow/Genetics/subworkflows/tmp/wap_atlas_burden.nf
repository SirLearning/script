#!/usr/bin/env nextflow
// WAPAtlas gene-burden Pearson correlation matrices.
//
// One process per A/B/D exon panel runs scripts/wap_atlas_burden.py.  The
// script reproduces the 52run selection, exclusion, minor-allele flip, trait
// complete-case sample sets, monomorphic-variant removal and mean imputation,
// then writes the common-layout upper-triangle matrices for each chromosome,
// mask and trait full-sample N.
//
// The destination is intentionally explicit and is checked only for our own
// target filenames.  This lets the LD writer publish its distinct files into
// the same atlas tree without this workflow requiring an empty directory.
//
// Pilot example (one chromosome, PH N=1981, staged locally):
//   nextflow run .../wap_atlas_burden.nf \
//     -c workflow/Genetics/nextflow.config \
//     --job test_plink --mod v1_1_exon \
//     --home_dir /data/home/tusr1/01projects/vmap4 \
//     --user_dir /data/home/tusr1 \
//     --src_dir /data/home/tusr1/git/script/src \
//     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
//     --burden_publish_dir /data/home/tusr1/01projects/vmap4/20stats.genome/62run_wap_atlas_burden/pilot_data \
//     --burden_ns 1981 \
//     --burden_chromosomes chr1A,chr1B,chr1D
//
// Full production command omits --burden_ns and --burden_chromosomes, and sets
// --burden_publish_dir to:
//   /data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/stats/v1_1_exon/atlas/full/data
//
// Launch only through the screened 62run screen procedure; activate conda env
// run before screen and again inside the screen command.
nextflow.enable.dsl=2

process burden_panel {
    tag "${panel}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '32 GB'
    maxForks 3
    errorStrategy 'terminate'
    publishDir "${params.burden_publish_dir}", mode: 'copy', overwrite: false, pattern: '*.bc'
    publishDir "${params.burden_publish_dir}", mode: 'copy', overwrite: false, pattern: '*.genes.tsv'
    input:
    tuple val(panel), val(chrom_list), val(ns_arg), val(masks_arg),
          val(expected_ns_arg), val(exclude_sha),
          path(bed), path(bim), path(fam), path(sets), path(wap), path(wgs),
          path(exclude), path(pheno), path(pca), path(burden_code)
    output:
    path('*.bc', emit: bc)
    path('*.genes.tsv', emit: genes)
    path('audit/*.tsv', emit: audit)
    script:
    """
    set -euo pipefail
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python '${burden_code}' run \
        --panel '${panel}' \
        --bed '${bed}' \
        --bim '${bim}' \
        --fam '${fam}' \
        --sets '${sets}' \
        --wap-counts '${wap}' \
        --wgs-counts '${wgs}' \
        --phenotype '${pheno}' \
        --pca '${pca}' \
        --exclude '${exclude}' \
        --exclude-sha '${exclude_sha}' \
        --out-dir . \
        --audit-dir audit \
        --masks '${masks_arg}' \
        --chromosomes '${chrom_list}' \
        --expected-ns '${expected_ns_arg}' \
        ${ns_arg}
    """
}

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') {
        error 'Expected test_plink/v1_1_exon'
    }
    if (!params.output_dir || !params.home_dir || !params.user_dir || !params.src_dir) {
        error 'output_dir, home_dir, user_dir and src_dir are required'
    }
    if (!params.burden_publish_dir) {
        error '--burden_publish_dir is required (fresh filenames only; other atlas files may exist)'
    }
    def publish_path = params.burden_publish_dir.toString()
    if (!publish_path.startsWith('/')) {
        error '--burden_publish_dir must be an absolute path'
    }
    def publish_file = new File(publish_path)
    if (publish_file.exists() && !publish_file.isDirectory()) {
        error "--burden_publish_dir exists and is not a directory: ${publish_path}"
    }

    def panels = (params.get('burden_panels') ?: 'A,B,D').toString().split(',').collect { it.trim() }.findAll { it }
    if (!panels || panels.any { !(it in ['A', 'B', 'D']) } || panels.toSet().size() != panels.size()) {
        error 'burden_panels must be a non-empty, unique subset of A,B,D'
    }
    def masks = (params.get('burden_masks') ?: 'plof,protein').toString().split(',').collect { it.trim() }.findAll { it }
    if (!masks || masks.any { !(it in ['plof', 'protein']) } || masks.toSet().size() != masks.size()) {
        error 'burden_masks must be a non-empty, unique subset of plof,protein'
    }
    def expected_ns = (params.get('burden_expected_ns') ?: '1981,1980,1965').toString().split(',').collect { it.trim() }.findAll { it }
    if (!expected_ns || expected_ns.any { !it.isInteger() } || expected_ns.toSet().size() != expected_ns.size()) {
        error 'burden_expected_ns must be a non-empty unique comma-separated integer list'
    }
    def requested_ns = null
    if (params.get('burden_ns')) {
        requested_ns = params.get('burden_ns').toString().split(',').collect { it.trim() }.findAll { it }
        if (!requested_ns || requested_ns.any { !it.isInteger() } || requested_ns.toSet().size() != requested_ns.size()) {
            error 'burden_ns must be a comma-separated unique integer list'
        }
        if (requested_ns.any { !(it in expected_ns) }) {
            error "burden_ns must be a subset of expected N labels: ${expected_ns.join(',')}"
        }
    }
    def requested_chroms = null
    if (params.get('burden_chromosomes')) {
        requested_chroms = params.get('burden_chromosomes').toString().split(',').collect { it.trim() }.findAll { it }
        if (!requested_chroms || requested_chroms.toSet().size() != requested_chroms.size()) {
            error 'burden_chromosomes must be a comma-separated unique list'
        }
        def known_chroms = panels.collectMany { panel ->
            (1..7).collect { number -> "chr${number}${panel}".toString() }
        }
        if (requested_chroms.any { !(it in known_chroms) }) {
            error "burden_chromosomes contains a chromosome outside selected panels: ${requested_chroms.join(',')}"
        }
    }
    def ns_labels = requested_ns ?: expected_ns
    def ns_arg = requested_ns ? "--ns '${requested_ns.join(',')}'" : ''

    def root = "${params.output_dir}/${params.job}"
    def base = "${root}/process/${params.mod}"
    def info = "${root}/stats/${params.mod}/info"
    def pheno_path = params.get('burden_pheno') ? params.get('burden_pheno').toString() :
        "${base}/sample/wap_v2.pheno.tsv"
    def pca_path = params.get('burden_pca') ? params.get('burden_pca').toString() :
        "${base}/assoc/pca/A.wap.pca.eigenvec"
    def exclude_path = params.get('burden_exclude_file') ?
        params.get('burden_exclude_file').toString() :
        "${params.home_dir}/20stats.genome/46run_v1_1_exon_vep_qc/N_codon_rows.tsv"
    def exclude_sha = params.get('burden_exclude_sha') ?
        params.get('burden_exclude_sha').toString().trim().toLowerCase() :
        '30de42acca23f2e42a03b6782a9ac9b3b5e30d457f6adcdc1fdba77a8390cefb'
    if (!(exclude_sha ==~ /[0-9a-f]{64}/)) {
        error '--burden_exclude_sha must be a 64-character SHA-256 hex digest'
    }

    def pheno = file(pheno_path, checkIfExists: true)
    def pca = file(pca_path, checkIfExists: true)
    def exclude = file(exclude_path, checkIfExists: true)
    def burden_code = file("${params.src_dir}/../scripts/wap_atlas_burden.py", checkIfExists: true)
    if (burden_code.name != 'wap_atlas_burden.py') {
        error 'Expected scripts/wap_atlas_burden.py'
    }

    def jobs = []
    panels.each { panel ->
        def panel_chroms = (1..7).collect { number -> "chr${number}${panel}".toString() }
        def chroms = panel_chroms
        if (requested_chroms) {
            chroms = requested_chroms.findAll { it in panel_chroms }
            if (!chroms) {
                error "No requested chromosome belongs to panel ${panel}: ${requested_chroms.join(',')}"
            }
        }
        chroms.each { chrom ->
            masks.each { mask ->
                ns_labels.each { label ->
                    ['bc', 'genes.tsv'].each { suffix ->
                        def target = new File("${publish_path}/${chrom}.${mask}.${label}.${suffix}")
                        if (target.exists()) {
                            error "Refusing to overwrite existing burden target: ${target}"
                        }
                    }
                }
            }
        }
        def prefix = "${base}/analysis_input/${panel}.analysis"
        def sets = file("${info}/${panel}.variant_sets.tsv", checkIfExists: true)
        def wap_counts = file("${base}/variant/${panel}.assoc.acount", checkIfExists: true)
        def wgs_counts = file("${base}/variant/${panel}.wgs_core.acount", checkIfExists: true)
        def bed = file("${prefix}.bed", checkIfExists: true)
        def bim = file("${prefix}.bim", checkIfExists: true)
        def fam = file("${prefix}.fam", checkIfExists: true)
        jobs << tuple(
            panel,
            chroms.join(','),
            ns_arg,
            masks.join(','),
            expected_ns.join(','),
            exclude_sha,
            bed, bim, fam, sets, wap_counts, wgs_counts,
            exclude, pheno, pca, burden_code
        )
    }
    if (!jobs) error 'No burden-panel jobs were constructed'
    log.info "burden jobs: ${jobs.size()} (panels=${panels.join(',')}; ns=${ns_labels.join(',')}; masks=${masks.join(',')})"
    burden_panel(Channel.fromList(jobs))
}
