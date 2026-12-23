#!/usr/bin/env nextflow
/*
 * Publish the midpoint-rooted counterparts of the tree panels.
 *
 * The published figures are drawn from the newick files as they are, which are
 * unrooted. These copies come from a midpoint-rooted tree with the same Q, cluster
 * and annotation tables, and every filename carries `_midpoint` so the two sets sit
 * side by side instead of one replacing the other.
 *
 * Covered mods and layouts:
 *   popstruct_v3_4dtv/plots/k<K>/<id>_midpoint[.composite].k<K>.png
 *   popstruct_v4_4dtv/plots/k<K>/<id>_midpoint[.composite].k<K>.png
 *   popstruct_wap{,_f3common,_maf5}/plots/k<K>/<id>_midpoint.composite.k<K>.png
 *   popstruct_wap{,_f3common,_maf5}/plots/{tree,k3,k8}/...midpoint...radial...png
 *
 * Every output is a FILE glob and the publishDir carries no pattern, so files are
 * copied one by one with their relative path intact. Declaring the directories
 * would replace the whole target directory and delete the unrooted panels.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/publish_midpoint_panels.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job popstruct --source_dir .../22popstruct.genome/23run_midpoint_panels \
 *     --v3_plots .../22popstruct.genome/11run_v3_common_maf05_ld/plots \
 *     --v4_plots .../22popstruct.genome/20run_v4_composites/plots
 */

nextflow.enable.dsl=2

params.job = 'popstruct'
params.source_dir = null
params.v3_plots = null
params.v4_plots = null

process publish_midpoint_panels {
    tag 'publish midpoint panels'
    cpus 1
    memory '2G'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/stats", mode: 'copy'
    errorStrategy 'terminate'

    input:
    path source_dir, stageAs: 'src'
    path v3_plots, stageAs: 'v3plots'
    path v4_plots, stageAs: 'v4plots'

    output:
    // Work-dir layout mirrors the publish layout, so the relative path survives.
    path 'popstruct_*/plots/*/*.png', emit: panel_pngs

    script:
    """
    set -euo pipefail
    shopt -s nullglob

    # v3 composites: unrooted, midpoint, and the layout variants (NJ and FastTree,
    # root-bar / sqrt). Every name carries its variant suffix, so the loop picks up
    # new variants without touching the earlier figures.
    for f in ${v3_plots}/k*/v3.4dtv.*_midpoint*.png; do
        [ -s "\$f" ] || continue
        K=\$(basename "\$(dirname "\$f")")
        mkdir -p "popstruct_v3_4dtv/plots/\${K}"
        cp -f "\$f" "popstruct_v3_4dtv/plots/\${K}/"
    done

    # v4 composites
    for f in ${v4_plots}/k*/v4.4dtv.*_midpoint*.png; do
        [ -s "\$f" ] || continue
        K=\$(basename "\$(dirname "\$f")")
        mkdir -p "popstruct_v4_4dtv/plots/\${K}"
        cp -f "\$f" "popstruct_v4_4dtv/plots/\${K}/"
    done

    # WAP composites and radial panels. Only the intended names are copied: an
    # earlier trial wrote "<id>.composite_midpoint.k<K>.composite.k<K>.png" (the
    # helper appends its own suffix), and those strays must not reach the archive.
    for MOD in popstruct_wap popstruct_wap_f3common popstruct_wap_maf5; do
        for SUB in k3 k5 k8 k10 tree; do
            [ -d ${source_dir}/plots/\${MOD}/\${SUB} ] || continue
            mkdir -p "\${MOD}/plots/\${SUB}"
            for f in ${source_dir}/plots/\${MOD}/\${SUB}/*_midpoint*.composite.k*.png \\
                     ${source_dir}/plots/\${MOD}/\${SUB}/*.midpoint*.radial*.png; do
                [ -s "\$f" ] || continue
                cp -f "\$f" "\${MOD}/plots/\${SUB}/"
            done
        done
    done

    N=\$(find popstruct_* -type f | wc -l)
    echo "files staged: \${N}"
    find popstruct_* -type f -printf '%P\\n' | sort
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.source_dir || !params.v3_plots || !params.v4_plots) {
        error 'publish_midpoint_panels: --output_dir, --job, --source_dir, --v3_plots and --v4_plots are required.'
    }
    publish_midpoint_panels(
        file(params.source_dir, checkIfExists: true),
        file(params.v3_plots, checkIfExists: true),
        file(params.v4_plots, checkIfExists: true),
    )
}
