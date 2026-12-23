#!/usr/bin/env nextflow
/*
 * Publish the 10,000-site IQ-TREE trial next to the WAP neighbour-joining tree.
 *
 * The search ran in 20popstruct.genome/76run_iqtree_vs_nj and left its newick
 * in the run folder. This entry only renames those files into the stats info
 * tree. It does not rebuild the tree and it does not touch
 * wap.wholegenome.all.nj.*.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/publish_iqtree_trial.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job popstruct --mod popstruct_wap_maf5 \
 *     --user_dir /data/home/tusr1 \
 *     --source_dir .../76run_iqtree_vs_nj \
 *     --run_id wap.wholegenome.n10000
 */

nextflow.enable.dsl=2

params.job = 'popstruct'
params.mod = 'popstruct_wap_maf5'
params.source_dir = null
params.run_id = 'wap.wholegenome.n10000'

process publish_iqtree_trial {
    tag "publish iqtree: ${params.run_id}"
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info",
        mode: 'copy',
        saveAs: { fn ->
            if (fn == 'n10000.iqtree.treefile') return "${params.run_id}.iqtree.nwk"
            if (fn == 'n10000.nwk') return "${params.run_id}.nj.nwk"
            if (fn == 'n10000.compare.tsv') return "${params.run_id}.iqtree.compare.tsv"
            return null
        }
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs",
        mode: 'copy',
        saveAs: { fn ->
            if (fn == 'n10000.iqtree.iqtree') return "${params.run_id}.iqtree.report.iqtree"
            return null
        }
    cpus 1
    memory '2.GB'
    errorStrategy 'terminate'

    input:
    path treefile
    path nj_nwk
    path compare_tsv
    path report

    output:
    path 'n10000.iqtree.treefile', emit: tree
    path 'n10000.nwk', emit: nj
    path 'n10000.compare.tsv', emit: compare
    path 'n10000.iqtree.iqtree', emit: report

    script:
    """
    set -euo pipefail
    test -s n10000.iqtree.treefile
    test -s n10000.nwk
    test -s n10000.compare.tsv
    test -s n10000.iqtree.iqtree
    echo "staged IQ-TREE newick, same-site NJ, comparison table and model report"
    """
}

workflow {
    if (!params.output_dir || !params.source_dir || !params.user_dir) {
        error 'publish_iqtree_trial: --output_dir, --source_dir and --user_dir are required.'
    }
    def source = file(params.source_dir)
    publish_iqtree_trial(
        file("${source}/n10000.iqtree.treefile", checkIfExists: true),
        file("${source}/n10000.nwk", checkIfExists: true),
        file("${source}/n10000.compare.tsv", checkIfExists: true),
        file("${source}/n10000.iqtree.iqtree", checkIfExists: true),
    )
}
