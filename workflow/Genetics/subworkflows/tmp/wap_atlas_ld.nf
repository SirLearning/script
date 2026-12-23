#!/usr/bin/env nextflow
// WAPAtlas unphased-dosage LD pipeline.
//
// Stage order:
//   manifest -> one extract-arm task per arm -> one merge-chromosome task per
//   chromosome -> compile atlas_r2 -> one engine task per chromosome.
//
// The engine consumes sorted single-reference-chromosome SNP-major BED/BIM/FAM
// produced by the merge stage.  The manifest supplies each chromosome length
// from infra.wheat.ref_v1.  Only new files are written: the stage directory must
// be absent or empty, engine output directories are fresh task work dirs, and
// every publishDir refuses to overwrite.
//
// Pilot example (one short chr6D interval, staged in the run directory):
//   cd /data/home/tusr1/01projects/vmap4/20stats.genome/61run_wap_atlas_ld
//   conda activate run
//   nextflow run /data/home/tusr1/git/script/workflow/Genetics/subworkflows/tmp/wap_atlas_ld.nf \
//     -c /data/home/tusr1/git/script/workflow/Genetics/nextflow.config \
//     --user_dir /data/home/tusr1 \
//     --src_dir /data/home/tusr1/git/script/src \
//     --wap_atlas_ld_source_dir /data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_check_mac \
//     --wap_atlas_ld_keep /data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_1_exon/sample/assoc.common.keep \
//     --wap_atlas_ld_stage_dir /data/home/tusr1/01projects/vmap4/20stats.genome/61run_wap_atlas_ld/pilot_chr6D_1M_2M \
//     --wap_atlas_ld_chromosomes chr6D \
//     --wap_atlas_ld_start_bp 1000000 \
//     --wap_atlas_ld_end_bp 2000000
//
// Full production omits --wap_atlas_ld_chromosomes and the two pilot boundaries
// and uses a new staged directory (publish only after integration approval).
// Production Nextflow must be launched under conda env run, before and inside the
// screen session; each task itself runs in the stats environment.
nextflow.enable.dsl=2

// maxForks must be explicit integer constants for stable Nextflow scheduling.
process wap_atlas_ld_manifest {
    tag 'wap_atlas_ld manifest'
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '2 GB'
    maxForks 1
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.wap_atlas_ld_stage_dir}", mode: 'copy', overwrite: false, pattern: 'wap_atlas_ld.manifest.tsv'

    input:
    path extract_script

    output:
    path 'wap_atlas_ld.manifest.tsv', emit: manifest

    script:
    """
    set -euo pipefail
    export WAP_ATLAS_LD_SRC="${params.src_dir}/python"
    python '${extract_script}' manifest > wap_atlas_ld.manifest.tsv
    """
}

process wap_atlas_ld_extract_arm {
    tag "${arm} ${chrom}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus { (params.wap_atlas_ld_extract_threads ?: 6).toString().toInteger() }
    memory { "${params.wap_atlas_ld_extract_memory_mb ?: 24576} MB" }
    maxForks 4
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.wap_atlas_ld_stage_dir}/logs", mode: 'copy', overwrite: false, pattern: "arm.${label}.record.tsv"

    input:
    tuple val(arm), val(chrom), val(length), val(label),
          path(source_pgen), path(source_pvar), path(source_psam)
    path keep
    path extract_script

    output:
    path("arm.${label}.record.tsv"), emit: record
    tuple val(chrom), val(length), val(arm),
          path("extract/arms/${label}/${label}.wap.plink2.pgen"),
          path("extract/arms/${label}/${label}.wap.plink2.pvar"),
          path("extract/arms/${label}/${label}.wap.plink2.psam"),
          emit: arm_files

    script:
    """
    set -euo pipefail
    export WAP_ATLAS_LD_SRC="${params.src_dir}/python"
    python '${extract_script}' --plink2 plink2 extract-arm \
        --source-dir . \
        --keep '${keep}' \
        --extract-dir extract \
        --arm ${arm} \
        --threads ${task.cpus} \
        --memory-mb ${params.wap_atlas_ld_extract_memory_mb ?: 24576} \
        --expected-samples ${params.wap_atlas_ld_expected_samples ?: 1993} \
        | tee 'arm.${label}.record.tsv'
    """
}

process wap_atlas_ld_merge_chromosome {
    tag "${chrom}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus { (params.wap_atlas_ld_merge_threads ?: 8).toString().toInteger() }
    memory { "${params.wap_atlas_ld_merge_memory_mb ?: 65536} MB" }
    maxForks 1
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.wap_atlas_ld_stage_dir}/bfile", mode: 'copy', overwrite: false,
        pattern: 'extract/chromosomes/*', saveAs: { filename -> file(filename).name }
    publishDir "${params.wap_atlas_ld_stage_dir}/logs", mode: 'copy', overwrite: false, pattern: "merge.${chrom}.record.tsv"

    input:
    tuple val(chrom), val(length), val(arms), path(pgens), path(pvars), path(psams)
    path keep
    path extract_script

    output:
    path("merge.${chrom}.record.tsv"), emit: record
    tuple val(chrom), val(length),
          path("extract/chromosomes/${chrom}.wap.plink2.bed"),
          path("extract/chromosomes/${chrom}.wap.plink2.bim"),
          path("extract/chromosomes/${chrom}.wap.plink2.fam"),
          emit: bfile

    script:
    def labels = arms.collect { arm -> String.format('chr%03d', arm.toString().toInteger()) }
    def pgen0 = pgens[0]
    def pgen1 = pgens[1]
    def pvar0 = pvars[0]
    def pvar1 = pvars[1]
    def psam0 = psams[0]
    def psam1 = psams[1]
    """
    set -euo pipefail
    export WAP_ATLAS_LD_SRC="${params.src_dir}/python"
    mkdir -p 'extract/arms/${labels[0]}' 'extract/arms/${labels[1]}'
    ln -s "\$PWD/${pgen0}" 'extract/arms/${labels[0]}/${labels[0]}.wap.plink2.pgen'
    ln -s "\$PWD/${pvar0}" 'extract/arms/${labels[0]}/${labels[0]}.wap.plink2.pvar'
    ln -s "\$PWD/${psam0}" 'extract/arms/${labels[0]}/${labels[0]}.wap.plink2.psam'
    ln -s "\$PWD/${pgen1}" 'extract/arms/${labels[1]}/${labels[1]}.wap.plink2.pgen'
    ln -s "\$PWD/${pvar1}" 'extract/arms/${labels[1]}/${labels[1]}.wap.plink2.pvar'
    ln -s "\$PWD/${psam1}" 'extract/arms/${labels[1]}/${labels[1]}.wap.plink2.psam'
    test -r 'extract/arms/${labels[0]}/${labels[0]}.wap.plink2.pgen'
    test -r 'extract/arms/${labels[0]}/${labels[0]}.wap.plink2.pvar'
    test -r 'extract/arms/${labels[0]}/${labels[0]}.wap.plink2.psam'
    test -r 'extract/arms/${labels[1]}/${labels[1]}.wap.plink2.pgen'
    test -r 'extract/arms/${labels[1]}/${labels[1]}.wap.plink2.pvar'
    test -r 'extract/arms/${labels[1]}/${labels[1]}.wap.plink2.psam'
    python '${extract_script}' --plink2 plink2 merge-chromosome \
        --extract-dir extract \
        --keep '${keep}' \
        --chrom ${chrom} \
        --threads ${task.cpus} \
        --memory-mb ${params.wap_atlas_ld_merge_memory_mb ?: 65536} \
        --expected-samples ${params.wap_atlas_ld_expected_samples ?: 1993} \
        | tee 'merge.${chrom}.record.tsv'
    """
}

process wap_atlas_ld_compile_engine {
    tag 'compile atlas_r2'
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '4 GB'
    maxForks 1
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.wap_atlas_ld_stage_dir}/bin", mode: 'copy', overwrite: false, pattern: 'atlas_r2'
    publishDir "${params.wap_atlas_ld_stage_dir}/logs", mode: 'copy', overwrite: false, pattern: 'compile_atlas_r2.log'

    input:
    path engine_src

    output:
    path 'atlas_r2', emit: bin
    path 'compile_atlas_r2.log', emit: log

    script:
    def cxx = params.wap_atlas_ld_cxx ?: 'x86_64-conda-linux-gnu-g++'
    """
    set -euo pipefail
    CXX='${cxx}'
    if ! command -v "\$CXX" >/dev/null 2>&1; then
        CXX="\$(command -v x86_64-conda-linux-gnu-g++ || command -v g++)"
    fi
    if [ -z "\$CXX" ]; then
        echo 'No C++17 compiler found (missing ${cxx}, x86_64-conda-linux-gnu-g++, and g++)' >&2
        exit 1
    fi
    {
        echo "CXX=\$CXX"
        "\$CXX" --version
        "\$CXX" -O3 -march=native -std=c++17 -fopenmp '${engine_src}' -o atlas_r2
    } > compile_atlas_r2.log 2>&1
    chmod +x atlas_r2
    """
}

process wap_atlas_ld_run_engine {
    tag "${chrom}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus { (params.wap_atlas_ld_engine_threads ?: 16).toString().toInteger() }
    memory { "${params.wap_atlas_ld_engine_memory_mb ?: 65536} MB" }
    maxForks 1
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.wap_atlas_ld_publish_dir}", mode: 'copy', overwrite: false,
        pattern: 'out/*.ld', saveAs: { filename -> file(filename).name }
    publishDir "${params.wap_atlas_ld_publish_dir}", mode: 'copy', overwrite: false,
        pattern: 'out/*.density.tsv', saveAs: { filename -> file(filename).name }
    publishDir "${params.wap_atlas_ld_stage_dir}/logs", mode: 'copy', overwrite: false, pattern: "atlas.${chrom}.log"

    input:
    tuple val(chrom), val(length), path(bed), path(bim), path(fam)
    path engine_bin

    output:
    tuple val(chrom), val(length),
          path("out/${chrom}.0.ld"),
          path("out/${chrom}.1000.ld"),
          path("out/${chrom}.5000.ld"),
          path("out/${chrom}.50000.ld"),
          path("out/${chrom}.100000.ld"),
          path("out/${chrom}.density.tsv"),
          emit: results
    path("atlas.${chrom}.log"), emit: log

    script:
    def prefix = "${chrom}.wap.plink2"
    def engine_path = engine_bin.toString()
    def engine_cmd = engine_path.contains('/') ? engine_path : "./${engine_path}"
    def bounds = (params.wap_atlas_ld_start_bp != null && params.wap_atlas_ld_end_bp != null)
        ? " ${params.wap_atlas_ld_start_bp} ${params.wap_atlas_ld_end_bp}"
        : ''
    """
    set -euo pipefail
    export OMP_NUM_THREADS=${task.cpus}
    mkdir -p out
    '${engine_cmd}' '${prefix}' '${chrom}' ${length} out ${task.cpus}${bounds} 2>&1 | tee 'atlas.${chrom}.log'
    """
}

workflow {
    if (!params.user_dir || !params.src_dir) {
        error '--user_dir and --src_dir are required'
    }
    if (!params.wap_atlas_ld_source_dir || !params.wap_atlas_ld_keep || !params.wap_atlas_ld_stage_dir || !params.wap_atlas_ld_publish_dir) {
        error '--wap_atlas_ld_source_dir, --wap_atlas_ld_keep, --wap_atlas_ld_stage_dir and --wap_atlas_ld_publish_dir are required'
    }

    def stage_path = params.wap_atlas_ld_stage_dir.toString()
    def stage_dir = new File(stage_path)
    if (!stage_dir.isAbsolute()) {
        error "--wap_atlas_ld_stage_dir must be absolute: ${stage_path}"
    }
    def publish_path = params.wap_atlas_ld_publish_dir.toString()
    def publish_dir = new File(publish_path)
    if (!publish_dir.isAbsolute()) {
        error "--wap_atlas_ld_publish_dir must be absolute: ${publish_path}"
    }
    def stage_norm = stage_dir.toPath().normalize()
    def publish_norm = publish_dir.toPath().normalize()
    if (publish_norm.startsWith(stage_norm) || stage_norm.startsWith(publish_norm)) {
        error "--wap_atlas_ld_stage_dir and --wap_atlas_ld_publish_dir must not overlap: ${stage_path} vs ${publish_path}"
    }
    if (stage_dir.exists()) {
        if (!stage_dir.isDirectory()) {
            error "--wap_atlas_ld_stage_dir exists and is not a directory: ${stage_path}"
        }
        def current = stage_dir.list()
        if (current != null && current.length > 0) {
            def allow_existing = (params.wap_atlas_ld_allow_existing_stage ?: false).toString().toBoolean()
            if (!allow_existing) {
                error "WAPAtlas LD stages create only new files; require an absent or empty stage directory: ${stage_path}"
            }
            def allowed_existing = ['bin', 'logs', 'wap_atlas_ld.manifest.tsv']
            def unexpected = current.findAll { entry -> !allowed_existing.contains(entry) }
            if (unexpected) {
                error "Existing stage contains unexpected entries when resume reuse is enabled: ${unexpected}"
            }
        }
    }

    def valid_chromosomes = (1..7).collectMany { number ->
        ['A', 'B', 'D'].collect { subgenome -> "chr${number}${subgenome}".toString() }
    }
    def chrom_raw = params.wap_atlas_ld_chromosomes
    def requested = []
    if (chrom_raw instanceof Boolean) {
        error '--wap_atlas_ld_chromosomes was supplied with an empty selector; omit it to request all chromosomes or name chr1A..chr7D'
    }
    if (chrom_raw != null) {
        def raw_tokens = chrom_raw instanceof List
            ? chrom_raw.collect { it == null ? '' : it.toString().trim() }
            : chrom_raw.toString().split(',', -1).collect { it.trim() }
        if (raw_tokens.isEmpty() || raw_tokens.any { it.isEmpty() }) {
            error '--wap_atlas_ld_chromosomes was supplied with an empty selector; omit it to request all chromosomes or name chr1A..chr7D'
        }
        requested = raw_tokens
    }
    if (requested) {
        if (requested.toSet().size() != requested.size()) {
            error "Duplicate chromosomes requested: ${requested.join(',')}"
        }
        def unknown = requested.findAll { !valid_chromosomes.contains(it) }
        if (unknown) {
            error "Unknown chromosome(s) requested: ${unknown.join(',')}; expected chr1A..chr7D"
        }
    }

    def start_raw = params.wap_atlas_ld_start_bp
    def end_raw = params.wap_atlas_ld_end_bp
    def start_supplied = start_raw != null
    def end_supplied = end_raw != null
    if (start_supplied && (start_raw instanceof Boolean || start_raw.toString().trim().isEmpty())) {
        error '--wap_atlas_ld_start_bp was supplied but empty'
    }
    if (end_supplied && (end_raw instanceof Boolean || end_raw.toString().trim().isEmpty())) {
        error '--wap_atlas_ld_end_bp was supplied but empty'
    }
    if (start_supplied != end_supplied) {
        error '--wap_atlas_ld_start_bp and --wap_atlas_ld_end_bp must be supplied together'
    }
    def has_start = start_supplied && end_supplied
    def start_bp = 0L
    def end_bp = 0L
    if (has_start) {
        start_bp = start_raw.toString().trim().toLong()
        end_bp = end_raw.toString().trim().toLong()
        if (start_bp < 1L || end_bp < start_bp) {
            error "Invalid pilot interval: ${start_bp}-${end_bp} (expected 1 <= start <= end)"
        }
    }

    def source_dir = file(params.wap_atlas_ld_source_dir, checkIfExists: true).toString()
    def keep = file(params.wap_atlas_ld_keep, checkIfExists: true)
    def extract_script = params.wap_atlas_ld_extract_script
        ? file(params.wap_atlas_ld_extract_script, checkIfExists: true)
        : file("${params.src_dir}/../scripts/wap_atlas_ld_extract.py", checkIfExists: true)
    def engine_src = params.wap_atlas_ld_engine_src
        ? file(params.wap_atlas_ld_engine_src, checkIfExists: true)
        : file("${params.src_dir}/../scripts/atlas_r2.cpp", checkIfExists: true)

    def extract_threads = (params.wap_atlas_ld_extract_threads ?: 6).toString().toInteger()
    def extract_memory_mb = (params.wap_atlas_ld_extract_memory_mb ?: 24576).toString().toInteger()
    def extract_max_forks = 4
    def merge_threads = (params.wap_atlas_ld_merge_threads ?: 8).toString().toInteger()
    def merge_memory_mb = (params.wap_atlas_ld_merge_memory_mb ?: 65536).toString().toInteger()
    def merge_max_forks = 1
    def engine_threads = (params.wap_atlas_ld_engine_threads ?: 16).toString().toInteger()
    def engine_memory_mb = (params.wap_atlas_ld_engine_memory_mb ?: 65536).toString().toInteger()
    def engine_max_forks = 1

    log.info "WAPAtlas LD: stage=${stage_path} (PLINK/log staging only); publish=${publish_path} (LD/density only); chromosomes=${requested ?: 'all 21'}; pilot=${has_start ? "${start_bp}-${end_bp}" : 'none'}"
    log.info "WAPAtlas LD: extract ${extract_threads} cpus x ${extract_max_forks} forks, ${extract_memory_mb} MB; merge ${merge_threads} cpus x ${merge_max_forks} forks, ${merge_memory_mb} MB; engine ${engine_threads} cpus x ${engine_max_forks} forks, ${engine_memory_mb} MB"

    wap_atlas_ld_manifest(Channel.value(extract_script))
    def ch_manifest = wap_atlas_ld_manifest.out.manifest
        .splitCsv(header: true, sep: '\t')
        .filter { row -> !requested || requested.contains(row.chrom.toString()) }
        .ifEmpty { error 'No chromosome manifest rows matched the requested chromosomes' }

    def ch_arms = ch_manifest.flatMap { row ->
        def chrom = row.chrom.toString()
        def length = row.length_bp.toString().toLong()
        def arm_tokens = row.arms.toString().split(',').collect { it.trim() }.findAll { it }
        def arm_tuples = []
        arm_tokens.each { token ->
            def arm = token.toInteger()
            def label = String.format('chr%03d', arm)
            def base = "${source_dir}/${label}.plink2"
            arm_tuples << tuple(
                arm,
                chrom,
                length,
                label,
                file("${base}.pgen", checkIfExists: true),
                file("${base}.pvar", checkIfExists: true),
                file("${base}.psam", checkIfExists: true)
            )
        }
        return arm_tuples
    }

    def ch_merge_input = wap_atlas_ld_extract_arm(ch_arms, Channel.value(keep), Channel.value(extract_script))
        .arm_files
        .groupTuple(by: 0)
        .map { chrom, lengths, arms, pgens, pvars, psams ->
            def order = (0..<arms.size()).toList().sort { left, right ->
                arms[left].toString().toInteger() <=> arms[right].toString().toInteger()
            }
            return tuple(
                chrom,
                lengths[0],
                order.collect { arms[it] },
                order.collect { pgens[it] },
                order.collect { pvars[it] },
                order.collect { psams[it] }
            )
        }

    def ch_merge = wap_atlas_ld_merge_chromosome(ch_merge_input, Channel.value(keep), Channel.value(extract_script))
    def ch_engine_bin = wap_atlas_ld_compile_engine(Channel.value(engine_src)).bin.first()

    wap_atlas_ld_run_engine(ch_merge.bfile, ch_engine_bin)
}
