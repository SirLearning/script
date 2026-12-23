#!/usr/bin/env nextflow
/*
 * Republish the radial tree figures after the rooting-label fix.
 *
 * `plot_radial_tree` used to hard-code "midpoint-rooted (no outgroup)" in the
 * subtitle although no step in the pipeline ever re-rooted a tree. The figures were
 * redrawn in 22run_radial_redraw with an honest label; this entry copies them over
 * the old files.
 *
 * The inputs are an explicit file list rather than a pattern, because the target
 * paths differ per mod (plots/tree, plots/k3, plots/k8) and a glob would either
 * miss a level or copy the PNGs flat.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/republish_radial_trees.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job popstruct --source_dir .../22popstruct.genome/22run_radial_redraw
 */

nextflow.enable.dsl=2

params.job = 'popstruct'
params.source_dir = null

process republish_radial_trees {
    tag 'republish radial trees'
    cpus 1
    memory '2.GB'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/stats", mode: 'copy'
    errorStrategy 'terminate'

    input:
    path source_dir, stageAs: 'src'

    output:
    path '*/plots/tree/*.png', emit: tree_panels
    path '*/plots/k*/*.png', emit: cluster_panels

    script:
    """
    set -euo pipefail
    shopt -s nullglob
    for MOD in popstruct_wap popstruct_wap_f3common popstruct_wap_maf5; do
        for SUB in tree k3 k8; do
            [ -d ${source_dir}/\${MOD}/plots/\${SUB} ] || continue
            mkdir -p "\${MOD}/plots/\${SUB}"
            cp -f ${source_dir}/\${MOD}/plots/\${SUB}/*.png "\${MOD}/plots/\${SUB}/" 2>/dev/null || true
        done
    done
    echo "tree panels: \$(ls */plots/tree/*.png 2>/dev/null | wc -l)"
    echo "cluster panels: \$(ls */plots/k*/*.png 2>/dev/null | wc -l)"
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.source_dir) {
        error 'republish_radial_trees: --output_dir, --job and --source_dir are required.'
    }
    republish_radial_trees(file(params.source_dir, checkIfExists: true))
}
