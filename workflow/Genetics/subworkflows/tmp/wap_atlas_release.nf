#!/usr/bin/env nextflow
// WAPAtlas LD release pipeline.
//
// One setup task compiles the approved OpenMP engine and obtains the
// chromosome manifest from the approved extract API.  One release task per
// chromosome then owns the complete handoff for that chromosome:
//
//   * extract the two source arms (or accept two already recoded arms),
//   * export each recoded arm to SNP-major BED/BIM/FAM with PLINK2,
//   * verify both arms have the same 1,993 FAM IDs in the same order,
//   * concatenate the two BED payloads under one magic header, concatenate
//     the BIM rows, and keep one FAM file,
//   * validate the merged BED size, chromosome, sample order, and positions,
//   * run ./atlas_r2 on the merged bfile and emit all five LD layers plus the
//     density TSV.
//
// Only .ld and .density.tsv files are published.  Intermediate genotypes stay
// in Nextflow task work directories and are never published.
//
// Production launch (single run-local guarded launcher):
//   source ~/.bashrc && conda activate run
//   export PATH="$PATH:/data/home/tusr1/miniconda3/bin"
//   export CONDA_OVERRIDE_CUDA=""
//   export NXF_OFFLINE=true
//   export NXF_DISABLE_CHECK_LATEST=true
//   export NXF_ANSI_LOG=false
//   cd /data/home/tusr1/01projects/vmap4/20stats.genome/64run_wap_atlas_release
//   /data/home/tusr1/01projects/vmap4/20stats.genome/64run_wap_atlas_release/production_launch_checked.sh
//
// The equivalent Nextflow invocation, with production options as absolute paths:
//   nextflow -log /data/home/tusr1/01projects/vmap4/20stats.genome/64run_wap_atlas_release/production/release_wap_atlas_release.nextflow.log \
//       run /data/home/tusr1/git/script/workflow/Genetics/subworkflows/tmp/wap_atlas_release.nf \
//       -ansi-log false \
//       -c /data/home/tusr1/git/script/workflow/Genetics/nextflow.config \
//       -c /data/home/tusr1/01projects/vmap4/20stats.genome/64run_wap_atlas_release/release_resources.config \
//       -w /data/home/tusr1/01projects/vmap4/20stats.genome/64run_wap_atlas_release/production/work \
//       --user_dir /data/home/tusr1 \
//       --src_dir /data/home/tusr1/git/script/src \
//       --wap_atlas_release_source_dir /data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_check_mac \
//       --wap_atlas_release_keep /data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_1_exon/sample/assoc.common.keep \
//       --wap_atlas_release_publish_dir /data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/stats/v1_1_exon/atlas/full/data \
//       --wap_atlas_release_reuse_tsv /data/home/tusr1/01projects/vmap4/20stats.genome/64run_wap_atlas_release/reuse_chr6D_v6.tsv
//
// The optional --wap_atlas_release_reuse_tsv input maps a chromosome to two
// already recoded arm prefixes and their SHA-256 hashes:
//   chrom<TAB>arm<TAB>prefix<TAB>pgen_sha256<TAB>pvar_sha256<TAB>psam_sha256
// This is used to validate (and, when supplied in production, reuse) the
// completed chr035/chr036 recoded inputs from the v6 pilot without modifying
// that run.
//
// Production validation requires a fresh scan and publisher below the target
// data directory.  Every per-chromosome task reserves 8 CPUs and 40 GB; at most
// six run concurrently (48 CPUs and 240 GB of requested memory).
nextflow.enable.dsl=2

process wap_atlas_release_setup {
    tag 'wap_atlas_release setup'
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '2 GB'
    maxForks 1
    errorStrategy 'terminate'
    stageInMode 'symlink'

    input:
    path extract_script
    path engine_src

    output:
    path 'wap_atlas_release.manifest.tsv', emit: manifest
    path 'atlas_r2', emit: engine
    path 'engine.compile.log', emit: compile_log

    script:
    """
    set -euo pipefail
    export WAP_ATLAS_LD_SRC="${params.src_dir}/python"
    python '${extract_script}' manifest > wap_atlas_release.manifest.tsv
    x86_64-conda-linux-gnu-g++ -O3 -march=native -std=c++17 -fopenmp '${engine_src}' -o atlas_r2 2> engine.compile.log
    test -x atlas_r2
    """
}

process wap_atlas_release_chromosome {
    tag "${chrom}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 8
    memory '40 GB'
    maxForks 6
    errorStrategy 'terminate'
    stageInMode 'symlink'
    publishDir "${params.wap_atlas_release_publish_dir}", mode: 'copy', overwrite: false, pattern: '*.ld'
    publishDir "${params.wap_atlas_release_publish_dir}", mode: 'copy', overwrite: false, pattern: '*.density.tsv'

    input:
    tuple val(chrom), val(length_bp), val(arms), val(labels),
          val(mode), val(reuse_checks),
          path(pgens), path(pvars), path(psams)
    path keep
    path extract_script
    path engine_bin

    output:
    path "${chrom}.0.ld", emit: ld0
    path "${chrom}.1000.ld", emit: ld1000
    path "${chrom}.5000.ld", emit: ld5000
    path "${chrom}.50000.ld", emit: ld50000
    path "${chrom}.100000.ld", emit: ld100000
    path "${chrom}.density.tsv", emit: density

    script:
    def arm0 = arms[0].toString().toInteger()
    def arm1 = arms[1].toString().toInteger()
    def label0 = labels[0].toString()
    def label1 = labels[1].toString()
    def mode_text = mode.toString()
    def prefix0 = mode_text == 'reuse'
        ? "${label0}.wap.plink2"
        : "extract/arms/${label0}/${label0}.wap.plink2"
    def prefix1 = mode_text == 'reuse'
        ? "${label1}.wap.plink2"
        : "extract/arms/${label1}/${label1}.wap.plink2"
    """
    set -euo pipefail
    export OMP_NUM_THREADS=8
    export WAP_ATLAS_LD_SRC="${params.src_dir}/python"

    if [ '${mode_text}' = 'reuse' ]; then
        cat > reuse.expected.sha256 <<'REUSE_HASH_EOF'
${reuse_checks}
REUSE_HASH_EOF
        sha256sum -c reuse.expected.sha256
    else
        python '${extract_script}' --plink2 plink2 extract-arm --source-dir . --keep '${keep}' --extract-dir extract --arm ${arm0} --threads 8 --memory-mb 38000 --expected-samples 1993
        python '${extract_script}' --plink2 plink2 extract-arm --source-dir . --keep '${keep}' --extract-dir extract --arm ${arm1} --threads 8 --memory-mb 38000 --expected-samples 1993
    fi

    mkdir -p arm_bed
    plink2 --pfile '${prefix0}' --make-bed --allow-extra-chr --threads 8 --memory 38000 --out arm_bed/${label0}.wap > makebed.${label0}.log 2>&1
    plink2 --pfile '${prefix1}' --make-bed --allow-extra-chr --threads 8 --memory 38000 --out arm_bed/${label1}.wap > makebed.${label1}.log 2>&1

    for label in ${label0} ${label1}; do
        bed="arm_bed/\${label}.wap.bed"
        bim="arm_bed/\${label}.wap.bim"
        fam="arm_bed/\${label}.wap.fam"
        [ -f "\$bed" ]
        [ -f "\$bim" ]
        [ -f "\$fam" ]
        head -c 3 "\$bed" | cmp -s - <(printf '\\x6c\\x1b\\x01')
        [ "\$(wc -l < "\$fam")" -eq 1993 ]
        n_snp=\$(wc -l < "\$bim")
        bps=\$(( (1993 + 3) / 4 ))
        expected=\$(( 3 + n_snp * bps ))
        actual=\$(stat -c %s "\$bed")
        [ "\$actual" -eq "\$expected" ]
    done
    cmp -s arm_bed/${label0}.wap.fam arm_bed/${label1}.wap.fam

    mkdir -p merged
    cat arm_bed/${label0}.wap.bed > merged/${chrom}.wap.plink2.bed
    tail -c +4 arm_bed/${label1}.wap.bed >> merged/${chrom}.wap.plink2.bed
    cat arm_bed/${label0}.wap.bim arm_bed/${label1}.wap.bim > merged/${chrom}.wap.plink2.bim
    cp arm_bed/${label0}.wap.fam merged/${chrom}.wap.plink2.fam

    head -c 3 merged/${chrom}.wap.plink2.bed | cmp -s - <(printf '\\x6c\\x1b\\x01')
    [ "\$(wc -l < merged/${chrom}.wap.plink2.fam)" -eq 1993 ]
    awk -v chrom='${chrom}' -v max='${length_bp}' 'NF != 6 || \$1 != chrom {exit 1} {p=\$4+0; if (p < 1 || p > max || p <= last) exit 1; last=p}' merged/${chrom}.wap.plink2.bim
    total_variants=\$(wc -l < merged/${chrom}.wap.plink2.bim)
    [ "\$total_variants" -gt 0 ]
    expected=\$(( 3 + total_variants * ((1993 + 3) / 4) ))
    actual=\$(stat -c %s merged/${chrom}.wap.plink2.bed)
    [ "\$actual" -eq "\$expected" ]
    awk 'NR > 1 && NF > 0 {print \$1}' '${keep}' > keep.ids
    [ "\$(wc -l < keep.ids)" -eq 1993 ]
    cut -f2 merged/${chrom}.wap.plink2.fam > fam.ids
    cmp -s keep.ids fam.ids

    ./atlas_r2 'merged/${chrom}.wap.plink2' '${chrom}' ${length_bp} . 8
    for suffix in 0 1000 5000 50000 100000; do
        [ -f "${chrom}.\${suffix}.ld" ]
    done
    [ -f '${chrom}.density.tsv' ]
    """
}

workflow {

    if (!params.user_dir || !params.src_dir) {
        error 'params.user_dir and params.src_dir are required'
    }
    if (!params.wap_atlas_release_source_dir) {
        error '--wap_atlas_release_source_dir is required'
    }
    if (!params.wap_atlas_release_keep) {
        error '--wap_atlas_release_keep is required'
    }
    if (!params.wap_atlas_release_publish_dir) {
        error '--wap_atlas_release_publish_dir is required'
    }

    def source_dir = file(params.wap_atlas_release_source_dir, checkIfExists: true).toString()
    def keep = file(params.wap_atlas_release_keep, checkIfExists: true)
    def extract_script = params.containsKey('wap_atlas_release_extract_script')
        ? file(params.wap_atlas_release_extract_script, checkIfExists: true)
        : file("${params.src_dir}/../scripts/wap_atlas_ld_extract.py", checkIfExists: true)
    def engine_src = params.containsKey('wap_atlas_release_engine_src')
        ? file(params.wap_atlas_release_engine_src, checkIfExists: true)
        : file("${params.src_dir}/../scripts/atlas_r2.cpp", checkIfExists: true)

    def publish_path = params.wap_atlas_release_publish_dir.toString()
    def publish_dir = file(publish_path)
    if (!publish_dir.exists()) {
        error "WAPAtlas release publish directory does not exist: ${publish_path}"
    }
    if (!publish_dir.isDirectory()) {
        error "WAPAtlas release publish path is not a directory: ${publish_path}"
    }
    def publish_conflicts = publish_dir.list().findAll { name ->
        name.endsWith('.ld') || name.endsWith('.density.tsv')
    }
    if (publish_conflicts) {
        error "Refusing to publish over existing LD/density targets in ${publish_path}: ${publish_conflicts.take(10)}"
    }
    if (!publish_dir.toFile().canWrite()) {
        error "WAPAtlas release publish directory is not writable: ${publish_path}"
    }

    def valid_chromosomes = (1..7).collectMany { number ->
        ['A', 'B', 'D'].collect { subgenome -> "chr${number}${subgenome}".toString() }
    }
    def requested = []
    if (params.containsKey('wap_atlas_release_chromosomes')) {
        def raw = params.wap_atlas_release_chromosomes
        requested = raw instanceof List
            ? raw.collect { it.toString().trim() }.findAll { it }
            : raw.toString().split(',').collect { it.trim() }.findAll { it }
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

    def reuse_by_chrom = [:]
    if (params.containsKey('wap_atlas_release_reuse_tsv')) {
        def reuse_file = file(params.wap_atlas_release_reuse_tsv, checkIfExists: true)
        def lines = reuse_file.readLines()
        if (!lines || !lines[0].startsWith('chrom\tarm\tprefix\tpgen_sha256\tpvar_sha256\tpsam_sha256')) {
            error "Reuse TSV must start with header chrom<TAB>arm<TAB>prefix<TAB>pgen_sha256<TAB>pvar_sha256<TAB>psam_sha256: ${reuse_file}"
        }
        lines.drop(1).eachWithIndex { line, line_index ->
            if (!line.trim()) {
                return
            }
            def fields = line.split('\t', -1)
            if (fields.length != 6) {
                error "Reuse TSV line ${line_index + 2} must have 6 columns: ${reuse_file}"
            }
            def chrom = fields[0].trim()
            if (!valid_chromosomes.contains(chrom)) {
                error "Reuse TSV line ${line_index + 2} has unknown chromosome: ${chrom}"
            }
            def arm = fields[1].trim().toInteger()
            if (arm < 1 || arm > 42) {
                error "Reuse TSV line ${line_index + 2} has invalid arm: ${arm}"
            }
            def prefix = fields[2].trim()
            def hashes = fields[3..5].collect { it.trim() }
            if (hashes.any { !(it ==~ /^[0-9a-fA-F]{64}$/) }) {
                error "Reuse TSV line ${line_index + 2} must contain three SHA-256 hex digests: ${reuse_file}"
            }
            def entry = [
                arm: arm,
                label: String.format('chr%03d', arm),
                prefix: prefix,
                pgen: file("${prefix}.pgen", checkIfExists: true),
                pvar: file("${prefix}.pvar", checkIfExists: true),
                psam: file("${prefix}.psam", checkIfExists: true),
                pgen_sha: hashes[0].toLowerCase(),
                pvar_sha: hashes[1].toLowerCase(),
                psam_sha: hashes[2].toLowerCase()
            ]
            if (!reuse_by_chrom.containsKey(chrom)) {
                reuse_by_chrom[chrom] = [:]
            }
            if (reuse_by_chrom[chrom].containsKey(arm)) {
                error "Reuse TSV has duplicate ${chrom} arm ${arm}"
            }
            reuse_by_chrom[chrom][arm] = entry
        }
        reuse_by_chrom.each { chrom, arm_map ->
            if (arm_map.size() != 2) {
                error "Reuse TSV must provide exactly two arms for ${chrom}; found ${arm_map.keySet().sort()}"
            }
        }
    }

    log.info "WAPAtlas release: chromosomes=${requested ?: 'all 21'}; source=${source_dir}; publish=${publish_path}; reuse=${reuse_by_chrom.keySet().sort() ?: 'none'}"
    log.info "WAPAtlas release: one setup task plus one 8-CPU/40-GB task per chromosome; max six chromosome tasks concurrently"

    wap_atlas_release_setup(Channel.value(extract_script), Channel.value(engine_src))
    def ch_engine_bin = wap_atlas_release_setup.out.engine
    def ch_chrom_inputs = wap_atlas_release_setup.out.manifest
        .splitCsv(header: true, sep: '\t')
        .filter { row -> !requested || requested.contains(row.chrom.toString()) }
        .ifEmpty { error 'No chromosome manifest rows matched the requested chromosomes' }
        .map { row ->
            def chrom = row.chrom.toString()
            def length_bp = row.length_bp.toString().toLong()
            def arm_numbers = row.arms.toString().split(',').collect { it.trim() }.findAll { it }.collect { it.toInteger() }.sort()
            if (arm_numbers.size() != 2) {
                error "Manifest row for ${chrom} must have exactly two arms; got ${arm_numbers}"
            }
            def labels = arm_numbers.collect { arm -> String.format('chr%03d', arm) }
            def mode = reuse_by_chrom.containsKey(chrom) ? 'reuse' : 'extract'
            def pgens = []
            def pvars = []
            def psams = []
            def reuse_checks = ''
            if (mode == 'reuse') {
                def arm_map = reuse_by_chrom[chrom]
                if (arm_map.keySet().sort() != arm_numbers) {
                    error "Reuse arms for ${chrom} are ${arm_map.keySet().sort()}, but manifest arms are ${arm_numbers}"
                }
                arm_numbers.each { arm ->
                    def entry = arm_map[arm]
                    pgens << entry.pgen
                    pvars << entry.pvar
                    psams << entry.psam
                    reuse_checks += "${entry.pgen_sha}  ${entry.label}.wap.plink2.pgen\n"
                    reuse_checks += "${entry.pvar_sha}  ${entry.label}.wap.plink2.pvar\n"
                    reuse_checks += "${entry.psam_sha}  ${entry.label}.wap.plink2.psam\n"
                }
            } else {
                labels.each { label ->
                    def base = "${source_dir}/${label}.plink2"
                    pgens << file("${base}.pgen", checkIfExists: true)
                    pvars << file("${base}.pvar", checkIfExists: true)
                    psams << file("${base}.psam", checkIfExists: true)
                }
            }
            return tuple(chrom, length_bp, arm_numbers, labels, mode, reuse_checks, pgens, pvars, psams)
        }

    wap_atlas_release_chromosome(
        ch_chrom_inputs,
        Channel.value(keep),
        Channel.value(extract_script),
        ch_engine_bin
    )
}
