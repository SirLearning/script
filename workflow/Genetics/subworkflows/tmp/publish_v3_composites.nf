#!/usr/bin/env nextflow
/*
 * Publish the v3 per-subgenome composite panels and PCA figures.
 *
 * The figures are drawn by make_v3_composites.py in the run folder, because
 * building them needs the Q table, the cluster labels, the cohort table and the
 * tree together. This entry only copies the finished PNG/TSV into the publish
 * tree, so the write stays on the publishDir path.
 *
 * Layout under popstruct/stats/popstruct_v3_4dtv/:
 *   plots/k<K>/v3.4dtv.<sg>.composite.k<K>.png
 *   plots/k<K>/v3.4dtv.<sg>.map.k<K>.country.tsv
 *   plots/pca/v3.4dtv.<sg>.pca.<dimension>.png
 *   info/<sg>.admixture.k<K>.Q.tsv, <sg>.admixture.cv.tsv, <sg>.pca.scores.tsv
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/publish_v3_composites.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job popstruct --mod popstruct_v3_4dtv \
 *     --user_dir /data/home/tusr1 \
 *     --source_dir .../11run_v3_common_maf05_ld
 */

nextflow.enable.dsl=2

params.job = 'popstruct'
params.mod = 'popstruct_v3_4dtv'
params.source_dir = null
// Nextflow caches on input mtime and size, so a re-drawn PNG with an unchanged
// size can look identical and the publish is skipped. A 'force' marker file that
// changes only when the caller asks makes the invalidation explicit.
params.force = null

process publish_v3_composites {
    tag 'publish v3 composites'
    cpus 1
    memory '2.GB'
    stageInMode 'symlink'
    // Publish the files, not the directories: a pattern-less publishDir over a
    // declared directory output makes Nextflow replace that whole target directory,
    // which deletes figures other entries published into the same tree (it removed
    // the population/study PCA panels on 2026-12-11). Declaring the files with a
    // glob keeps the plots/k<K> and plots/pca sub-paths and copies only files.
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}", mode: 'copy'
    errorStrategy 'terminate'

    input:
    // stageAs is required: the source directory names are 'plots' and 'info', the
    // same as the declared outputs. Without renaming, Nextflow stages the input as
    // a symlink called 'plots', the script then writes through that symlink into
    // the source run folder, and the published 'plots' is the input itself -- which
    // is how the per-K TSV tables ended up beside the PNGs.
    path src_plots, stageAs: 'src_plots'
    path src_info, stageAs: 'src_info'
    val force

    output:
    // One glob per tree, not the directory itself: see the publishDir note above.
    // 'plots/*/*.png' covers plots/pca/*.png and plots/k<K>/*.png in one channel.
    path 'plots/*/*.png', emit: figures
    path 'info/*.tsv', emit: tables

    script:
    """
    set -euo pipefail
    echo "force marker: ${force}"
    # The output tree mirrors the publish layout the WAP composites already use:
    # plots/k<K>/ holds PNGs only, plots/pca/ the scatters, info/ every table.
    mkdir -p plots/pca info
    for kdir in ${src_plots}/k*; do
        [ -d "\$kdir" ] || continue
        name=\$(basename \$kdir)
        mkdir -p "plots/\${name}"
        # Four families are published: NJ and FastTree cladograms (no suffix /
        # _fasttree) and their phylogram supplements (_phylo / _fasttree_phylo).
        # Two superseded families live in the same source folder and are skipped:
        #   *_midpoint*  root/style trials from the layout sessions
        #   *_align*     aligned-tip variant; at 5,000+ tips it draws one full-height
        #                terminal line per tip and reads as a barcode
        for f in "\$kdir"/*.png; do
            case "\$(basename "\$f")" in
                *_midpoint*) continue ;;
                *_align*) continue ;;
            esac
            cp -f "\$f" "plots/\${name}/"
        done
        cp -f "\$kdir"/*.tsv info/ 2>/dev/null || true
    done
    if [ -d "${src_plots}/pca" ]; then
        cp -f ${src_plots}/pca/*.png plots/pca/ 2>/dev/null || true
    fi
    # Only the tables a legend or a reader needs: the per-subgenome Q, cluster,
    # CV evidence and PCA summaries. Intermediate site lists stay in the run folder.
    cp -f ${src_info}/*.k_evidence.tsv info/ 2>/dev/null || true
    cp -f ${src_info}/*.admixture.k*.Q.tsv info/ 2>/dev/null || true
    cp -f ${src_info}/*.clusters.k*.tsv info/ 2>/dev/null || true
    cp -f ${src_info}/*.pca.scores.tsv ${src_info}/*.pca.variance.tsv info/ 2>/dev/null || true
    echo "composite panels: \$(ls plots/k*/*.png 2>/dev/null | wc -l)"
    echo "pca panels: \$(ls plots/pca/*.png 2>/dev/null | wc -l)"
    echo "tables: \$(ls info/*.tsv 2>/dev/null | wc -l)"
    """
}

workflow {
    if (!params.output_dir || !params.user_dir || !params.source_dir) {
        error 'publish_v3_composites: --output_dir, --user_dir and --source_dir are required.'
    }
    publish_v3_composites(
        file("${params.source_dir}/plots", checkIfExists: true),
        file("${params.source_dir}/info", checkIfExists: true),
        // The marker changes only when the caller passes --force, which is the
        // explicit way to say "the figures were redrawn, publish them again".
        params.force ? "${params.force}" : 'static',
    )
}
