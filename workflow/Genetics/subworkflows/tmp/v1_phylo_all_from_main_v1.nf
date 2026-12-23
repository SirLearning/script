#!/usr/bin/env nextflow
/*
 * v1_phylo_all pfile dataset from main_v1.
 *
 * One process builds the ALL-selection sample bundle with the shared sample
 * writer, runs the all-sample filter for every arm, and publishes the pfiles.
 * The run root is transient inside the Nextflow task work directory; pfiles are
 * moved out of it before publishing so the final dataset is not a run copy.
 *
 * PublishDir mode is move. The Nextflow -work-dir (and now the task work
 * directory) must be on the same filesystem as --output_dir; otherwise the
 * move falls back to a copy. Launch from a vmap4 run folder, for example:
 *
 *   nextflow run .../subworkflows/tmp/v1_phylo_all_from_main_v1.nf \
 *     -c .../workflow/Genetics/nextflow.config \
 *     -work-dir /data1/dazheng_tusr1/nf_work/59run_v1_phylo_all \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod v1_phylo_all \
 *     --script_dir /data/home/tusr1/git/script/scripts \
 *     --main_dir /data1/.../process/main_v1 \
 *     --popdep_dir /data1/.../process/v1_popdep/keep80 \
 *     --plink2 /data/home/tusr1/miniconda3/envs/stats/bin/plink2 \
 *     --taxa_map /data/home/tusr1/01projects/vmap4/00data/05taxaBamMap/final.ALL.taxaBamMap.txt \
 *     --germplasm /data/home/tusr1/01projects/vmap4/00data/07germplasm/anno_merged_layer2_germplasm.json \
 *     --user_dir /data/home/tusr1
 */

nextflow.enable.dsl=2

params.script_dir = null
params.main_dir = null
params.popdep_dir = null
params.plink2 = null
params.taxa_map = null
params.germplasm = null
params.output_dir = null
params.job = null
params.mod = null
params.user_dir = null
params.arms = 'all'
params.jobs = 4
params.threads = 2
params.nice = 19
params.memory_mb = 8000

process v1_phylo_all_filter_pfiles {
    tag "${params.mod}"
    cpus 8
    memory '64.GB'
    maxForks 1
    errorStrategy 'terminate'
    conda "${params.user_dir}/miniconda3/envs/stats"

    publishDir "${params.output_dir}/${params.job}/process/${params.mod}",
        mode: 'move',
        overwrite: false,
        pattern: "chr*.plink2.{psam,pvar,pgen}"

    output:
    path "chr*.plink2.pgen", optional: true, emit: pgen
    path "chr*.plink2.pvar", optional: true, emit: pvar
    path "chr*.plink2.psam", optional: true, emit: psam

    script:
    """
    set -euo pipefail
    export PYTHONDONTWRITEBYTECODE=1
    export NUMBA_DISABLE_JIT=1
    export NUMBA_NUM_THREADS=1
    export NUMBA_CACHE_DIR=/tmp/v1_phylo_all_filter_numba_cache
    export OMP_NUM_THREADS=1
    export OMP_THREAD_LIMIT=1
    export OPENBLAS_NUM_THREADS=1
    export MKL_NUM_THREADS=1
    export NUMEXPR_NUM_THREADS=1
    export VECLIB_MAXIMUM_THREADS=1

    stage="\${PWD}/stage/59run_v1_phylo_all"
    mkdir -p "\${stage}"

    nice -n ${params.nice} "${params.user_dir}/miniconda3/envs/stats/bin/python" -B \
        "${params.script_dir}/v1_phylo_all_samples.py" \
        --run-dir "\${stage}" \
        --main-v1 "${params.main_dir}" \
        --taxa-map "${params.taxa_map}" \
        --germplasm "${params.germplasm}" \
        > sample_report.json

    nice -n ${params.nice} "${params.user_dir}/miniconda3/envs/stats/bin/python" -B \
        "${params.script_dir}/v1_phylo_all_filter.py" \
        --run-dir "\${stage}" \
        --main-dir "${params.main_dir}" \
        --popdep-dir "${params.popdep_dir}" \
        --plink2 "${params.plink2}" \
        --taxa-map "${params.taxa_map}" \
        --germplasm "${params.germplasm}" \
        --arms ${params.arms} \
        --only-incomplete \
        --execute \
        --jobs ${params.jobs} \
        --threads ${params.threads} \
        --nice ${params.nice} \
        --memory-mb ${params.memory_mb} \
        > filter_report.json

    shopt -s nullglob
    for pfile in "\${stage}/v1_phylo"/chr*.plink2.pgen \
                  "\${stage}/v1_phylo"/chr*.plink2.pvar \
                  "\${stage}/v1_phylo"/chr*.plink2.psam; do
        mv -- "\${pfile}" .
    done
    """
}

workflow {
    if (!params.script_dir || !params.main_dir || !params.popdep_dir || !params.plink2 ||
        !params.taxa_map || !params.germplasm || !params.output_dir || !params.job ||
        !params.mod || !params.user_dir) {
        error 'v1_phylo_all_from_main_v1: --script_dir, --main_dir, --popdep_dir, --plink2, --taxa_map, --germplasm, --output_dir, --job, --mod, and --user_dir are required'
    }
    if (!(params.mod.toString() ==~ /[A-Za-z0-9_.-]+/)) {
        error "v1_phylo_all_from_main_v1: --mod must be a simple dataset name: ${params.mod}"
    }

    def target = file("${params.output_dir}/${params.job}/process/${params.mod}")
    if (target.exists()) {
        error "v1_phylo_all_from_main_v1: refusing to overwrite existing dataset ${target}"
    }
    log.info "v1_phylo_all_from_main_v1: publishing pfiles to ${target}"

    v1_phylo_all_filter_pfiles()
}
