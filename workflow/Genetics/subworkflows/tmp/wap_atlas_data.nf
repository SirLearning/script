#!/usr/bin/env nextflow
// WAP Association Atlas production publisher for both HTML editions.
//
// The published full/data folder is produced by the LD and burden workflows.
// This workflow reads those real LD/burden/density tiles (no genotypes are
// re-read) and runs wap_atlas_data_aux.py to create two fresh auxiliary
// objects: lite.json for the 84 family lead windows and density.json from all
// 21 density.tsv files.  The same validated 52/59/60 pairing and GFF checks
// used by the embedded-data builder supply the lead vector.
//
// Preflight fails before any task if the exact .0.ld or any of the 105 LD, 21
// density, or 252 burden/gene files are missing; build_lite may fall back to a
// 1 kb preview, so --require-aux alone cannot prove exact LD.  The
// UI-owned scripts/wap_atlas.html template supplies the two literal script
// markers.  One mandatory architecture clone-gene TSV under
// src/resource/tmp/clone_gene is staged and passed to both HTML assemblies with
// --clone-architecture only; the WAP clone TSV is not staged or hashed.  The
// workflow then builds and publishes both agreed
// self-contained outputs without overwriting any existing file:
//   <atlas_publish_dir>/WAP_Atlas.html
//   <atlas_publish_dir>/full/index.html
// The auxiliary JSON files and the LD/burden/density data folder are task
// intermediates or pre-existing inputs, not publication targets of this
// workflow.  Existing targets are rejected during preflight.
//
// Production invocation (launch through the screened 63run manager only):
//   --atlas_publish_dir /data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/stats/v1_1_exon/atlas
// The full-data input is always <atlas_publish_dir>/full/data.  An explicit
// --atlas_full_data_dir is accepted only when its canonical path equals that
// exact published data directory, because <atlas_publish_dir>/full/index.html
// loads its full tiles from the relative "data/" folder beside itself.
// Conda env run must be activated before screen and again inside the screen
// command.
nextflow.enable.dsl=2

process wap_atlas_data_aux {
    tag 'wap_atlas_data aux'
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '24 GB'
    errorStrategy 'terminate'
    input:
    path summary
    path gff
    path aux_code
    path data_code
    path tiles_code
    val full_data_dir
    val aux_args
    output:
    path 'lite.json', emit: lite
    path 'density.json', emit: density
    script:
    """
    set -euo pipefail
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 POLARS_MAX_THREADS=1
    python '${aux_code}' \\
        --summary '${summary}' \\
        --gff '${gff}' \\
        ${aux_args} \\
        --full-data-dir '${full_data_dir}' \\
        --output-lite lite.json \\
        --output-density density.json
    """
}

process wap_atlas_data {
    tag 'wap_atlas_data lite+full'
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '24 GB'
    errorStrategy 'terminate'
    publishDir "${params.atlas_publish_dir}", mode: 'copy', overwrite: false, pattern: 'WAP_Atlas.html'
    publishDir "${params.atlas_publish_dir}/full", mode: 'copy', overwrite: false, pattern: 'index.html'
    input:
    path summary
    path gff
    path template
    path tiles_js
    path runtime
    path data_code
    path html_code
    path clone_architecture
    path lite_json
    path density_json
    val data_args
    output:
    path 'WAP_Atlas.html', emit: lite_html
    path 'index.html', emit: full_html
    script:
    """
    set -euo pipefail
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 POLARS_MAX_THREADS=1

    python '${data_code}' \\
        --summary '${summary}' \\
        --gff '${gff}' \\
        ${data_args} \\
        --version lite \\
        --density '${density_json}' \\
        --lite '${lite_json}' \\
        --require-aux \\
        --runtime '${runtime}' \\
        --output-js atlas.lite.inline.js
    python '${html_code}' \\
        --template '${template}' \\
        --tiles-js '${tiles_js}' \\
        --clone-architecture '${clone_architecture}' \\
        --data-js atlas.lite.inline.js \\
        --output-html 'WAP_Atlas.html'

    python '${data_code}' \\
        --summary '${summary}' \\
        --gff '${gff}' \\
        ${data_args} \\
        --version full \\
        --density '${density_json}' \\
        --lite '${lite_json}' \\
        --require-aux \\
        --runtime '${runtime}' \\
        --output-js atlas.full.inline.js
    python '${html_code}' \\
        --template '${template}' \\
        --tiles-js '${tiles_js}' \\
        --clone-architecture '${clone_architecture}' \\
        --data-js atlas.full.inline.js \\
        --output-html 'index.html'
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod || !params.user_dir || !params.src_dir) {
        error 'wap_atlas_data: --output_dir, --job, --mod, --user_dir and --src_dir are required'
    }
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') {
        error 'wap_atlas_data: expected --job test_plink --mod v1_1_exon'
    }
    if (!params.atlas_publish_dir) {
        error 'wap_atlas_data: --atlas_publish_dir is required'
    }
    def publish_path = params.atlas_publish_dir.toString()
    if (!publish_path.startsWith('/')) {
        error 'wap_atlas_data: --atlas_publish_dir must be an absolute path'
    }
    def publish_file = new File(publish_path)
    if (publish_file.exists() && !publish_file.isDirectory()) {
        error "--atlas_publish_dir exists and is not a directory: ${publish_path}"
    }
    def full_dir = new File("${publish_path}/full")
    if (full_dir.exists() && !full_dir.isDirectory()) {
        error "--atlas_publish_dir/full exists and is not a directory: ${full_dir}"
    }

    def lite_target = new File("${publish_path}/WAP_Atlas.html")
    if (lite_target.exists()) {
        error "Refusing to overwrite existing atlas target: ${lite_target}"
    }
    def full_target = new File("${publish_path}/full/index.html")
    if (full_target.exists()) {
        error "Refusing to overwrite existing atlas target: ${full_target}"
    }

    def expected_full_data_path = new File("${publish_path}/full/data").getCanonicalPath()
    def supplied_full_data_path
    if (params.atlas_full_data_dir) {
        supplied_full_data_path = params.atlas_full_data_dir.toString()
        if (!supplied_full_data_path.startsWith('/')) {
            error 'wap_atlas_data: --atlas_full_data_dir must be an absolute path'
        }
    } else {
        supplied_full_data_path = expected_full_data_path
    }
    def supplied_full_data_canonical = new File(supplied_full_data_path).getCanonicalPath()
    if (supplied_full_data_canonical != expected_full_data_path) {
        error "wap_atlas_data: --atlas_full_data_dir must equal ${expected_full_data_path}; got ${supplied_full_data_path}"
    }
    def full_data_path = expected_full_data_path
    def full_data_file = file(full_data_path, checkIfExists: true)
    if (!full_data_file.isDirectory()) {
        error "--atlas_full_data_dir is not a directory: ${full_data_path}"
    }
    def expected_chroms = (1..7).collectMany { index ->
        ['A', 'B', 'D'].collect { sub -> "chr${index}${sub}" }
    }
    def missing_density = expected_chroms.collect { chrom ->
        "${chrom}.density.tsv"
    }.findAll { name ->
        !new File(full_data_path, name).isFile()
    }
    if (missing_density) {
        error "wap_atlas_data: full/data is missing all-21 density TSVs: ${missing_density.join(', ')}"
    }
    def missing_exact = expected_chroms.collect { chrom ->
        "${chrom}.0.ld"
    }.findAll { name ->
        !new File(full_data_path, name).isFile()
    }
    if (missing_exact) {
        error "wap_atlas_data: full/data is missing the exact .0.ld layers required under --require-aux: ${missing_exact.join(', ')}"
    }
    def expected_ld_layers = ['0', '1000', '5000', '50000', '100000']
    def missing_ld = expected_chroms.collectMany { chrom ->
        expected_ld_layers.findAll { layer ->
            !new File(full_data_path, "${chrom}.${layer}.ld").isFile()
        }.collect { layer -> "${chrom}.${layer}.ld" }
    }
    if (missing_ld) {
        error "wap_atlas_data: full/data is missing all-105 LD layers: ${missing_ld.join(', ')}"
    }
    def expected_burden_samples = ['1981', '1980', '1965']
    def missing_burden = []
    expected_chroms.each { chrom ->
        ['plof', 'protein'].each { mask ->
            expected_burden_samples.each { sample_count ->
                ['bc', 'genes.tsv'].each { suffix ->
                    def name = "${chrom}.${mask}.${sample_count}.${suffix}"
                    if (!new File(full_data_path, name).isFile()) {
                        missing_burden << name
                    }
                }
            }
        }
    }
    if (missing_burden) {
        error "wap_atlas_data: full/data is missing all-252 burden/gene files: ${missing_burden.join(', ')}"
    }

    def base = "${params.output_dir}/${params.job}/process/${params.mod}"
    def results = "${base}/analysis_results"
    def before_glob = "${results}/shards/*.results.tsv"
    if (params.atlas_before_glob) {
        before_glob = params.atlas_before_glob.toString()
    }
    def after_glob = "${results}/lmm_abd_production/*.lmm.results.tsv"
    if (params.atlas_after_glob) {
        after_glob = params.atlas_after_glob.toString()
    }
    def summary_path = "${results}/abd.lmm.inflation.production/abd.lmm.inflation.summary.tsv"
    if (params.atlas_summary) {
        summary_path = params.atlas_summary.toString()
    }
    def gff_path = '/data/public_data/wheat/00_genome/reference/annotation/gene/v1.1/wheat_v1.1_Lulab.gff3'
    if (params.atlas_gff) {
        gff_path = params.atlas_gff.toString()
    }

    def summary = file(summary_path, checkIfExists: true)
    def gff = file(gff_path, checkIfExists: true)
    def script_dir = "${params.src_dir}/../scripts"
    def template = file("${script_dir}/wap_atlas.html", checkIfExists: true)
    if (params.atlas_template) {
        template = file(params.atlas_template, checkIfExists: true)
    }
    def tiles_js = file("${script_dir}/wap_atlas_tiles.js", checkIfExists: true)
    if (params.atlas_tiles_js) {
        tiles_js = file(params.atlas_tiles_js, checkIfExists: true)
    }
    def runtime = file("${script_dir}/wap_atlas_data.js", checkIfExists: true)
    if (params.atlas_runtime) {
        runtime = file(params.atlas_runtime, checkIfExists: true)
    }
    def data_code = file("${script_dir}/wap_atlas_data.py", checkIfExists: true)
    if (params.atlas_data_code) {
        data_code = file(params.atlas_data_code, checkIfExists: true)
    }
    def aux_code = file("${script_dir}/wap_atlas_data_aux.py", checkIfExists: true)
    if (params.atlas_aux_code) {
        aux_code = file(params.atlas_aux_code, checkIfExists: true)
    }
    def tiles_code = file("${script_dir}/wap_atlas_tiles.py", checkIfExists: true)
    if (params.atlas_tiles_code) {
        tiles_code = file(params.atlas_tiles_code, checkIfExists: true)
    }
    def html_code = file("${script_dir}/wap_atlas_data_html.py", checkIfExists: true)
    if (params.atlas_html_code) {
        html_code = file(params.atlas_html_code, checkIfExists: true)
    }
    def clone_architecture = file(
        "${params.src_dir}/resource/tmp/clone_gene/plant_architecture_clone_genes.tsv",
        checkIfExists: true
    )

    def data_args = "--before-results-glob '${before_glob}' " +
        "--after-results-glob '${after_glob}'"
    def aux_args = data_args

    wap_atlas_data_aux(
        summary,
        gff,
        aux_code,
        data_code,
        tiles_code,
        full_data_path,
        aux_args,
    )
    def aux_lite = wap_atlas_data_aux.out.lite
    def aux_density = wap_atlas_data_aux.out.density

    wap_atlas_data(
        summary,
        gff,
        template,
        tiles_js,
        runtime,
        data_code,
        html_code,
        clone_architecture,
        aux_lite,
        aux_density,
        data_args,
    )
}
