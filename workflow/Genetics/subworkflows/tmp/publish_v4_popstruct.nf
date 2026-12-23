#!/usr/bin/env nextflow
/*
 * Publish the v4 (ploidy-clean) trees, ADMIXTURE results and composites.
 *
 * Layout produced under popstruct/:
 *   trees/v4_4dtv/{A,B,D}/        NJ + support + FastTree 20k + site counts
 *   trees/v4_4dtv/validation/     v3-v4 and NJ-ML comparison tables
 *   trees/v4_common_ld/{A,B,D}/   NJ on the ADMIXTURE marker set
 *   stats/popstruct_v4_4dtv/info/ Q tables, CV table, cluster tables, sample list
 *   stats/popstruct_v4_4dtv/plots/ CV curves
 *   stats/popstruct_v4_4dtv/plots/k<K>/ composite figures
 *   stats/popstruct_v4_4dtv/interactive/ combined Wheat Atlas HTML
 *
 * Every output here is declared as a FILE glob and the publishDir carries no
 * pattern. That combination copies files one by one and keeps the relative path,
 * so a subdirectory layout survives; a pattern-less publishDir over a declared
 * *directory* output instead replaces that whole target directory, which is how
 * publish_popstruct_trees.nf once deleted the population/study PCA panels in the
 * v3 tree. Never change these outputs back to plain directories.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/publish_v4_popstruct.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job popstruct --user_dir /data/home/tusr1 \
 *     --tree_dir .../22popstruct.genome/17run_v4_nj_4dtv_tree \
 *     --ld_dir .../22popstruct.genome/18run_v4_common_ld_tree \
 *     --admix_dir .../22popstruct.genome/19run_v4_admixture \
 *     --composite_dir .../22popstruct.genome/20run_v4_composites
 */

nextflow.enable.dsl=2

include { RUN_WHEAT_ATLAS } from '../local/partial/partial_wheat_atlas.nf'

params.job = 'popstruct'
params.mod = 'popstruct_v4_4dtv'
params.tree_dir = null
params.ld_dir = null
params.admix_dir = null
params.composite_dir = null

process publish_v4_trees {
    tag 'publish v4 trees'
    cpus 1
    memory '2.GB'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/trees", mode: 'copy'
    errorStrategy 'terminate'

    input:
    path tree_dir, stageAs: 'tree_src'
    path ld_dir, stageAs: 'ld_src'
    path composite_dir, stageAs: 'comp_src'

    output:
    path 'v4_4dtv/*/*', emit: v4_trees
    path 'v4_common_ld/*/*', emit: ld_trees

    script:
    """
    set -euo pipefail
    shopt -s nullglob
    mkdir -p v4_4dtv/validation v4_common_ld
    for SG in A B D; do
        mkdir -p "v4_4dtv/\${SG}" "v4_common_ld/\${SG}"

        # NJ topology + 5 Mb block bootstrap; this is the tree to quote.
        [ -s ${tree_dir}/work/\${SG}/\${SG}.main.nwk ] &&
            cp -f ${tree_dir}/work/\${SG}/\${SG}.main.nwk \\
                "v4_4dtv/\${SG}/v4.4dtv.\${SG}.nj.nwk"
        [ -s ${tree_dir}/trees/\${SG}/\${SG}.nj.nj.support.nwk ] &&
            cp -f ${tree_dir}/trees/\${SG}/\${SG}.nj.nj.support.nwk \\
                "v4_4dtv/\${SG}/v4.4dtv.\${SG}.nj.support.nwk"
        [ -s ${tree_dir}/trees/\${SG}/\${SG}.nj.nj.support.tsv ] &&
            cp -f ${tree_dir}/trees/\${SG}/\${SG}.nj.nj.support.tsv \\
                "v4_4dtv/\${SG}/v4.4dtv.\${SG}.nj.support.tsv"

        # FastTree cross-check on the fixed 20k draw; the support tree carries
        # SH-like local support, a different statistic from the block bootstrap.
        [ -s ${tree_dir}/trees/\${SG}/\${SG}.ml20k.nwk ] &&
            cp -f ${tree_dir}/trees/\${SG}/\${SG}.ml20k.nwk \\
                "v4_4dtv/\${SG}/v4.4dtv.\${SG}.fasttree20k.nwk"
        [ -s ${tree_dir}/trees/\${SG}/\${SG}.ml20k.support.nwk ] &&
            cp -f ${tree_dir}/trees/\${SG}/\${SG}.ml20k.support.nwk \\
                "v4_4dtv/\${SG}/v4.4dtv.\${SG}.fasttree20k.support.nwk"
        if [ -s ${tree_dir}/work/\${SG}/\${SG}.ml20k.sites.txt ]; then
            printf '%s\\t%s\\n' "\${SG}" \\
                "\$(wc -l < ${tree_dir}/work/\${SG}/\${SG}.ml20k.sites.txt)" \\
                > "v4_4dtv/\${SG}/v4.4dtv.\${SG}.fasttree20k.sites.tsv"
        fi

        [ -s ${tree_dir}/sites/\${SG}.site_counts.tsv ] &&
            cp -f ${tree_dir}/sites/\${SG}.site_counts.tsv \\
                "v4_4dtv/\${SG}/v4.4dtv.\${SG}.site_counts.tsv"
        [ -s ${tree_dir}/sites/\${SG}.mac_classes.tsv ] &&
            cp -f ${tree_dir}/sites/\${SG}.mac_classes.tsv \\
                "v4_4dtv/\${SG}/v4.4dtv.\${SG}.mac_classes.tsv"

        [ -s ${ld_dir}/trees/\${SG}/\${SG}.common_ld.nwk ] &&
            cp -f ${ld_dir}/trees/\${SG}/\${SG}.common_ld.nwk \\
                "v4_common_ld/\${SG}/v4.common_ld.\${SG}.nj.nwk"
        if [ -s ${ld_dir}/work/\${SG}/\${SG}.merged.bim ]; then
            printf '%s\\t%s\\t%s\\n' "\${SG}" \\
                "\$(wc -l < ${ld_dir}/work/\${SG}/\${SG}.merged.bim)" \\
                "\$(wc -l < ${ld_dir}/work/\${SG}/\${SG}.merged.fam)" \\
                > "v4_common_ld/\${SG}/v4.common_ld.\${SG}.sites.tsv"
        fi
    done

    # Midpoint-rooted copies from 20run_v4_composites/root_trees.py. The originals
    # above stay unrooted and remain the canonical topology: this cohort has no
    # clean outgroup (the largest hexaploid-free clade is 152 of 5,470 tips in A/B,
    # 151 of 5,270 in D), so a rooted copy exists only for tools that need a binary
    # root. The filenames carry "rooted" so the two cannot be mixed up.
    if [ -d ${composite_dir}/trees/rooted ]; then
        for SG in A B D; do
            for f in ${composite_dir}/trees/rooted/\${SG}.nj.rooted.nwk \\
                     ${composite_dir}/trees/rooted/\${SG}.fasttree20k.rooted.nwk; do
                [ -s "\$f" ] || continue
                NAME=\$(basename "\$f" | sed "s/^\${SG}\\.//")
                cp -f "\$f" "v4_4dtv/\${SG}/v4.4dtv.\${SG}.\${NAME}"
            done
        done
    fi

    for f in ${tree_dir}/trees/*/*.nj20k_vs_*.tsv \\
             ${tree_dir}/compare_v3_v4.summary.tsv \\
             ${tree_dir}/compare_v3_v4.tip_shift.tsv; do
        [ -s "\$f" ] && cp -f "\$f" v4_4dtv/validation/
    done
    echo "4dtv: \$(find v4_4dtv -type f | wc -l), common_ld: \$(find v4_common_ld -type f | wc -l)"
    """
}

process publish_v4_admixture {
    tag 'publish v4 admixture'
    cpus 1
    memory '2.GB'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}", mode: 'copy'
    errorStrategy 'terminate'

    input:
    path admix_dir, stageAs: 'admix_src'

    output:
    path 'info/*', emit: tables
    path 'plots/*.png', emit: plots

    script:
    """
    set -euo pipefail
    shopt -s nullglob
    mkdir -p info plots

    # Q tables are converted to sample+QK form by the run folder, not here: the
    # raw grid output is headerless and in fam order, and doing that join in bash
    # made this script fragile for no gain.
    for f in ${admix_dir}/archive/*.Q.tsv; do
        [ -s "\$f" ] && cp -f "\$f" info/
    done

    # Cluster tables, the clustered metadata and the CV evidence.
    for f in ${admix_dir}/info/*.clusters.k*.tsv \\
             ${admix_dir}/info/*.meta.clustered.k*.tsv \\
             ${admix_dir}/info/*.k_evidence.tsv \\
             ${admix_dir}/analysis/*.tsv; do
        [ -s "\$f" ] && cp -f "\$f" info/
    done
    awk '{print \$1}' ${admix_dir}/beds/hexaploid.keep > info/v4_hexaploid.keep.tsv

    for f in ${admix_dir}/analysis/plots/*.png; do
        [ -s "\$f" ] && cp -f "\$f" plots/
    done
    echo "info: \$(ls info | wc -l), plots: \$(ls plots | wc -l)"
    """
}

process publish_v4_composites {
    tag 'publish v4 composites'
    cpus 1
    memory '2.GB'
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}", mode: 'copy'
    errorStrategy 'terminate'

    input:
    path composite_dir, stageAs: 'comp_src'

    output:
    path 'plots/k*/*.png', emit: figures
    path 'info/*.tsv', emit: tables

    script:
    """
    set -euo pipefail
    shopt -s nullglob
    mkdir -p info
    for KDIR in ${composite_dir}/plots/k*; do
        [ -d "\$KDIR" ] || continue
        NAME=\$(basename "\$KDIR")
        mkdir -p "plots/\$NAME"
        # Four families are published: NJ and FastTree cladograms (no suffix /
        # _fasttree), and their phylogram supplements (_phylo / _fasttree_phylo).
        # Two superseded families sit in the same folder and are excluded:
        #   *_midpoint*  layout trials from an earlier session
        #   *_align*     the aligned-tip variant, which at 5,000+ tips draws one
        #                full-height terminal line per tip and reads as a barcode
        for f in "\$KDIR"/*.png; do
            case "\$(basename "\$f")" in
                *_midpoint*) continue ;;
                *_align*) continue ;;
            esac
            cp -f "\$f" "plots/\$NAME/"
        done
    done
    # Legend tables only: the per-tip dump stays in the run folder.
    for f in ${composite_dir}/info/*.levels.tsv ${composite_dir}/info/*.clusters.k*.tsv; do
        [ -s "\$f" ] && cp -f "\$f" info/
    done
    echo "composite figures: \$(find plots -name '*.png' | wc -l), tables: \$(ls info | wc -l)"
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.tree_dir || !params.ld_dir || !params.admix_dir) {
        error 'publish_v4_popstruct: --output_dir, --job, --tree_dir, --ld_dir and --admix_dir are required.'
    }
    publish_v4_trees(
        file(params.tree_dir, checkIfExists: true),
        file(params.ld_dir, checkIfExists: true),
        params.composite_dir ? file(params.composite_dir, checkIfExists: true) : [],
    )
    publish_v4_admixture(file(params.admix_dir, checkIfExists: true))
    if (params.composite_dir) {
        if (params.wheat_atlas_enabled != false) {
            RUN_WHEAT_ATLAS()
        }
        publish_v4_composites(file(params.composite_dir, checkIfExists: true))
    }
}
