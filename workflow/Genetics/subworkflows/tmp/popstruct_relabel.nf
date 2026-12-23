#!/usr/bin/env nextflow
/*
 * Republish a published ADMIXTURE Q table with its components renumbered by size.
 *
 * `collect_admixture` now calls `order_components_by_size` so a fresh run already
 * writes Q1 = the largest component. A Q table published before that change keeps
 * ADMIXTURE's arbitrary column order, and editing the Python library alone does
 * not invalidate the Nextflow cache of the downstream plot-only stages (the task
 * hash covers the process script, not the imported module). Rewriting the Q table
 * here changes the file content, which both fixes the legend and forces the
 * cluster / composite / tree stages to re-execute against it.
 *
 * Every column keeps its values; only the column order changes, so no ADMIXTURE
 * run is repeated.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/popstruct_relabel.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job popstruct --mod popstruct_wap_f3common \
 *     --popstruct_run_id wap.wholegenome --k_list 2,3,4,5,6,7,8,9,10,11,12 \
 *     --bars_k 12 \
 *     --home_dir /data/home/tusr1/01projects/vmap4 \
 *     --user_dir /data/home/tusr1 --src_dir /data/home/tusr1/git/script/src
 */

nextflow.enable.dsl=2

params.job = 'popstruct'
params.mod = null
params.popstruct_run_id = 'wap.wholegenome'
params.k_list = '2,3,4,5,6,7,8,9,10,11,12'
params.bars_k = null
params.popstruct_admixture_group_col = 'country_name'

process relabel_q {
    tag "relabel Q: ${id} K=${k}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '8.GB'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.Q.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots/admixture", mode: 'copy', pattern: "*.png"

    input:
    tuple val(id), val(k), path(q_tsv), path(meta_tsv), val(draw_bars), val(group_col)

    output:
    path "${id}.admixture.k${k}.Q.tsv", emit: q
    path "${id}.admixture.k${k}.bars.png", optional: true, emit: bars

    script:
    // Groovy booleans interpolate as true/false; Python needs True/False.
    def py_bars = draw_bars ? 'True' : 'False'
    """
    #!/usr/bin/env python
    import sys

    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from infra.utils.io import load_df_from_tsv, save_df_to_tsv
    from genetics.genomics.population.admixture import (
        order_components_by_size,
        plot_ancestry_bars,
    )

    q = load_df_from_tsv("${q_tsv}")
    ordered = order_components_by_size({${k}: q})[${k}]
    save_df_to_tsv(ordered, "${id}.admixture.k${k}.Q.tsv")
    print("K=${k}: components renumbered by size")

    if ${py_bars}:
        meta = load_df_from_tsv("${meta_tsv}")
        plot_ancestry_bars(
            ordered, meta, ${k}, "${id}.admixture.k${k}.bars.png",
            group_col="${group_col}",
        )
    """
}

workflow {
    if (!params.output_dir || !params.mod || !params.user_dir || !params.src_dir) {
        error 'popstruct_relabel: --output_dir, --mod, --user_dir and --src_dir are required.'
    }
    def id = params.popstruct_run_id
    def info = "${params.output_dir}/${params.job}/stats/${params.mod}/info"
    def cohort = (params.popstruct_cohort ?: 'WAP').toString().toLowerCase()
    def meta_tsv = "${info}/${cohort}.sample.popstruct.meta.tsv"
    def ks = params.k_list.split(',').collect { it.trim() }.findAll { it }.collect { it as Integer }

    Channel.fromList(ks)
        .map { k ->
            tuple(
                id,
                k,
                file("${info}/${id}.admixture.k${k}.Q.tsv", checkIfExists: true),
                file(meta_tsv, checkIfExists: true),
                params.bars_k != null && "${params.bars_k}".toInteger() == k,
                params.popstruct_admixture_group_col ?: 'country_name',
            )
        }
        .set { ch_q }

    relabel_q(ch_q)
}
