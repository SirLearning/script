#!/usr/bin/env nextflow
/*
 * Reproducible 2,200,000-site subsample of v1_check_mac, three-class MAF/MAC
 * distributions, and PNG/PDF publication under a new stats module.
 *
 * Launch from /data/home/tusr1/01projects/vmap4/20stats.genome/69run_v1_check_mac_dist:
 *   nextflow run /data/home/tusr1/git/script/workflow/Genetics/subworkflows/tmp/v1_check_mac_dist.nf \
 *     -c /data/home/tusr1/git/script/workflow/Genetics/nextflow.config \
 *     --home_dir /data/home/tusr1/01projects/vmap4 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod v1_check_mac_dist
 */
nextflow.enable.dsl=2

params.counts_dir = null
params.target_total = 2200000
params.seed_base = 20261222

process dist_allocate_targets {
    tag "v1_check_mac_dist allocate targets"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '4 GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', overwrite: false, pattern: "*.sample_allocation.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', overwrite: false, pattern: "*.allocate.log"

    input:
    path counts_files

    output:
    path("v1_check_mac_dist.sample_allocation.tsv"), emit: allocation
    path("v1_check_mac_dist.allocate.log"), emit: logs

    script:
    """
    set -euo pipefail
    export NUMBA_CACHE_DIR="\$PWD/.numba_cache" MPLCONFIGDIR="\$PWD/.mplconfig"
    mkdir -p "\$NUMBA_CACHE_DIR" "\$MPLCONFIGDIR"
    python - <<'PY' > v1_check_mac_dist.allocate.log 2>&1
    from genetics.genomics.variant.v1_check_mac_dist import (
        allocate_largest_remainder,
        read_counts_table,
        write_allocation,
    )
    counts = read_counts_table(".")
    alloc = allocate_largest_remainder(
        counts,
        target_total=int("${params.target_total}"),
        base_seed=int("${params.seed_base}"),
    )
    write_allocation(alloc, "v1_check_mac_dist.sample_allocation.tsv")
    print(
        "SUCCESS allocation: rows=%d target_sum=%d nonempty=%d zero_quota=%d"
        % (
            len(alloc),
            int(alloc["target_sites"].sum()),
            int((alloc["n_snp_keep80"] > 0).sum()),
            int(((alloc["n_snp_keep80"] > 0) & (alloc["target_sites"] == 0)).sum()),
        )
    )
    PY
    """
}

process dist_sample_gcount {
    tag "${id}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '16 GB'
    maxForks 6
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', overwrite: false, pattern: "*.thin.log"

    input:
    tuple val(id), val(sg), val(target_sites), val(seed), path(pgen), path(pvar), path(psam)

    output:
    tuple val(id), val(sg), path("${id}.thin.gcount"), emit: gcount
    path("${id}.thin.log"), emit: logs

    script:
    """
    set -euo pipefail
    plink2 --pfile ${id}.plink2 \\
        --thin-count ${target_sites} \\
        --geno-counts cols=chrom,pos,homref,refalt,altxy \\
        --seed ${seed} \\
        --threads ${task.cpus} \\
        --memory 16000 \\
        --out ${id}.thin
    """
}

process dist_analyze_plot {
    tag "v1_check_mac_dist analyze and plot"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '16 GB'
    maxForks 1
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', overwrite: false, pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', overwrite: false, pattern: "*.pdf"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', overwrite: false, pattern: "*.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', overwrite: false, pattern: "*.dist.log"

    input:
    path allocation_tsv, stageAs: 'allocation.tsv'
    path gcount_files

    output:
    path("v1_check_mac_dist.*.png"), emit: pngs
    path("v1_check_mac_dist.*.pdf"), emit: pdfs
    path("v1_check_mac_dist.*.tsv"), emit: info
    path("v1_check_mac_dist.dist.log"), emit: logs

    script:
    """
    set -euo pipefail
    export NUMBA_CACHE_DIR="\$PWD/.numba_cache" MPLCONFIGDIR="\$PWD/.mplconfig"
    mkdir -p "\$NUMBA_CACHE_DIR" "\$MPLCONFIGDIR"
    python - <<'PY' > v1_check_mac_dist.dist.log 2>&1
    from genetics.genomics.variant.v1_check_mac_dist import run_analysis
    run_analysis("${allocation_tsv}", "*.thin.gcount", "v1_check_mac_dist")
    PY
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'v1_check_mac_dist: --output_dir, --job, and --mod are required.'
    }
    if (params.mod != 'v1_check_mac_dist') {
        error 'v1_check_mac_dist: --mod must be v1_check_mac_dist'
    }
    def base = "${params.output_dir}/${params.job}/process/v1_check_mac"
    def counts_dir = params.counts_dir ?: "${base}/variant"
    def counts = Channel.fromPath("${counts_dir}/*.counts.tsv", checkIfExists: true)
        .collect()
    dist_allocate_targets(counts)
    def tasks = dist_allocate_targets.out[0]
        .splitCsv(sep: '\t', header: true)
        .filter { row -> row.target_sites.toInteger() > 0 }
        .map { row ->
            def id = row.chrom
            tuple(
                id,
                row.sub_genome,
                row.target_sites.toInteger(),
                row.seed.toLong(),
                file("${base}/${id}.plink2.pgen", checkIfExists: true),
                file("${base}/${id}.plink2.pvar", checkIfExists: true),
                file("${base}/${id}.plink2.psam", checkIfExists: true),
            )
        }
    dist_sample_gcount(tasks)
    dist_analyze_plot(
        dist_allocate_targets.out[0],
        dist_sample_gcount.out[0].map { it[2] }.collect(),
    )
}
