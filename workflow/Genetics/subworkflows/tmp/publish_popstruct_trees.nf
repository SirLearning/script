#!/usr/bin/env nextflow
/*
 * Archive every population-structure tree into popstruct/trees/.
 *
 * Until now each tree was published only as a side effect of the process that
 * built it, so trees from different site sets and different cohorts were spread
 * across stats/<mod>/info/ with no common home. This entry assembles one
 * trees/<family>/ layout and publishes it with publishDir, which keeps the
 * write on the approved path. It moves nothing: every source file stays where
 * its producing run published it.
 *
 * Layout:
 *   trees/wap/{pruned,unpruned}/                    1,999 WAP, f3 sites
 *   trees/wap_f3common/{pruned,unpruned,allmaf}/    1,999 WAP, f3-common sites
 *   trees/wap_maf5/{all,window100kb,iqtree_n10000}/ 1,999 WAP, maf5 sites
 *   trees/v3_4dtv/{A,B,D}/                          5,475 / 5,475 / 5,283 tips
 *   trees/v3_4dtv/validation/                       NJ vs FastTree comparisons
 *   trees/v3_4dtv/sites/                            the 4DTv marker lists
 *
 * trees/index.tsv records, for each archived tree, its family, cohort, marker
 * set, tip count and the run folder it came from, so a figure legend can be
 * written without reading any progress log.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/publish_popstruct_trees.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job popstruct --user_dir /data/home/tusr1 \
 *     --v3_trees /data/home/tusr1/01projects/vmap4/22popstruct.genome/08run_nj_4dtv_bootstrap
 */

nextflow.enable.dsl=2

params.job = 'popstruct'
params.v3_trees = null

process archive_popstruct_trees {
    tag 'archive popstruct trees'
    cpus 1
    memory '4.GB'
    // No pattern: the declared output is the trees directory itself, and a glob
    // pattern is matched against files inside it, so 'trees/**' selects nothing
    // and the publish silently copies zero files.
    publishDir "${params.output_dir}/${params.job}", mode: 'copy'
    errorStrategy 'terminate'

    input:
    path wap_info, stageAs: 'wap_info'
    path f3c_info, stageAs: 'f3c_info'
    path maf5_info, stageAs: 'maf5_info'
    path v3_dir, stageAs: 'v3'

    output:
    path 'trees'

    script:
    """
    set -euo pipefail
    mkdir -p trees/{wap,wap_f3common,wap_maf5,v3_4dtv}
    mkdir -p trees/wap/{pruned,unpruned}
    mkdir -p trees/wap_f3common/{pruned,unpruned,allmaf}
    mkdir -p trees/wap_maf5/{all,window100kb,iqtree_n10000}
    mkdir -p trees/v3_4dtv/{A,B,D,validation,sites}

    # --- WAP cohort, f3 panel sites ---------------------------------------
    cp -f ${wap_info}/wap.wholegenome.nj.nwk              trees/wap/pruned/wap.nj.nwk
    cp -f ${wap_info}/wap.wholegenome.nj.support.nwk      trees/wap/pruned/wap.nj.support.nwk
    cp -f ${wap_info}/wap.wholegenome.nj.support.tsv      trees/wap/pruned/wap.nj.support.tsv
    cp -f ${wap_info}/wap.wholegenome.unpruned.nj.nwk     trees/wap/unpruned/wap.unpruned.nj.nwk
    cp -f ${wap_info}/wap.wholegenome.unpruned.nj.support.nwk \\
        trees/wap/unpruned/wap.unpruned.nj.support.nwk

    # --- WAP cohort, f3-common panel sites --------------------------------
    cp -f ${f3c_info}/wap.wholegenome.nj.nwk              trees/wap_f3common/pruned/wap_f3common.nj.nwk
    cp -f ${f3c_info}/wap.wholegenome.nj.support.nwk      trees/wap_f3common/pruned/wap_f3common.nj.support.nwk
    cp -f ${f3c_info}/wap.wholegenome.nj.support.tsv      trees/wap_f3common/pruned/wap_f3common.nj.support.tsv
    cp -f ${f3c_info}/wap.wholegenome.unpruned.nj.nwk     trees/wap_f3common/unpruned/wap_f3common.unpruned.nj.nwk
    cp -f ${f3c_info}/wap.wholegenome.unpruned.nj.support.nwk \\
        trees/wap_f3common/unpruned/wap_f3common.unpruned.nj.support.nwk
    cp -f ${f3c_info}/wap.wholegenome.allmaf.nj.nwk       trees/wap_f3common/allmaf/wap_f3common.allmaf.nj.nwk
    cp -f ${f3c_info}/wap.wholegenome.allmaf.nj.support.nwk \\
        trees/wap_f3common/allmaf/wap_f3common.allmaf.nj.support.nwk
    cp -f ${f3c_info}/wap.wholegenome.allmaf.unpruned.nj.nwk \\
        trees/wap_f3common/allmaf/wap_f3common.allmaf.unpruned.nj.nwk

    # --- WAP cohort, maf5 sites ------------------------------------------
    cp -f ${maf5_info}/wap.wholegenome.all.nj.nwk              trees/wap_maf5/all/wap_maf5.nj.nwk
    cp -f ${maf5_info}/wap.wholegenome.all.nj.support.nwk      trees/wap_maf5/all/wap_maf5.nj.support.nwk
    cp -f ${maf5_info}/wap.wholegenome.window100kb.nj.nwk      trees/wap_maf5/window100kb/wap_maf5.window100kb.nj.nwk
    cp -f ${maf5_info}/wap.wholegenome.window100kb.nj.support.nwk \\
        trees/wap_maf5/window100kb/wap_maf5.window100kb.nj.support.nwk
    cp -f ${maf5_info}/wap.wholegenome.n10000.nj.nwk           trees/wap_maf5/iqtree_n10000/wap_maf5.n10000.nj.nwk
    cp -f ${maf5_info}/wap.wholegenome.n10000.iqtree.nwk       trees/wap_maf5/iqtree_n10000/wap_maf5.n10000.iqtree.nwk

    # --- v3 cohort, four-fold degenerate sites, per subgenome ------------
    for SG in A B D; do
        cp -f ${v3_dir}/work/\${SG}/\${SG}.main.nwk         trees/v3_4dtv/\${SG}/v3.4dtv.\${SG}.nj.nwk
        cp -f ${v3_dir}/trees/\${SG}/\${SG}.nj.nj.support.nwk \\
            trees/v3_4dtv/\${SG}/v3.4dtv.\${SG}.nj.support.nwk
        cp -f ${v3_dir}/trees/\${SG}/\${SG}.nj.nj.support.tsv \\
            trees/v3_4dtv/\${SG}/v3.4dtv.\${SG}.nj.support.tsv
        if [ -s ${v3_dir}/trees/\${SG}/\${SG}.ml20000.nwk ]; then
            cp -f ${v3_dir}/trees/\${SG}/\${SG}.ml20000.nwk \\
                trees/v3_4dtv/\${SG}/v3.4dtv.\${SG}.fasttree20k.nwk
        fi
        if [ -s ${v3_dir}/work/\${SG}/\${SG}.ml20000.sites.txt ]; then
            cp -f ${v3_dir}/work/\${SG}/\${SG}.ml20000.sites.txt \\
                trees/v3_4dtv/\${SG}/v3.4dtv.\${SG}.fasttree20k.sites.txt
        fi
        # D was validated before the script was generalised, so its FastTree tree
        # and site list carry the 20k spelling rather than 20000.
        if [ ! -s trees/v3_4dtv/\${SG}/v3.4dtv.\${SG}.fasttree20k.nwk ] \\
                && [ -s ${v3_dir}/trees/\${SG}/\${SG}.ml20k.nwk ]; then
            cp -f ${v3_dir}/trees/\${SG}/\${SG}.ml20k.nwk \\
                trees/v3_4dtv/\${SG}/v3.4dtv.\${SG}.fasttree20k.nwk
        fi
        if [ ! -s trees/v3_4dtv/\${SG}/v3.4dtv.\${SG}.fasttree20k.sites.txt ] \\
                && [ -s ${v3_dir}/work/\${SG}/\${SG}.ml20k.sites.txt ]; then
            cp -f ${v3_dir}/work/\${SG}/\${SG}.ml20k.sites.txt \\
                trees/v3_4dtv/\${SG}/v3.4dtv.\${SG}.fasttree20k.sites.txt
        fi
    done

    # The comparison tables are enumerated explicitly: the A/B names and the D
    # names differ, and a glob would either miss a file or pick up a log.
    cp -f ${v3_dir}/trees/A/A.nj20000_vs_ml20000.tsv trees/v3_4dtv/validation/A.nj20000_vs_ml20000.tsv
    cp -f ${v3_dir}/trees/A/A.nj20000_vs_njfull.tsv  trees/v3_4dtv/validation/A.nj20000_vs_njfull.tsv
    cp -f ${v3_dir}/trees/B/B.nj20000_vs_ml20000.tsv trees/v3_4dtv/validation/B.nj20000_vs_ml20000.tsv
    cp -f ${v3_dir}/trees/B/B.nj20000_vs_njfull.tsv  trees/v3_4dtv/validation/B.nj20000_vs_njfull.tsv
    cp -f ${v3_dir}/trees/D/D.nj20k_vs_ml20k.tsv     trees/v3_4dtv/validation/D.nj20k_vs_ml20k.tsv
    cp -f ${v3_dir}/trees/D/D.nj20k_vs_njfull.tsv    trees/v3_4dtv/validation/D.nj20k_vs_njfull.tsv
    cp -f ${v3_dir}/run_summary.json                 trees/v3_4dtv/run_summary.json

    # --- marker lists ----------------------------------------------------
    cp -f ${v3_dir}/../06run_4dtv_v3_intersect/wap.4dtv.v3.A.strict.snplist \
        trees/v3_4dtv/sites/A.4dtv.snplist
    cp -f ${v3_dir}/../06run_4dtv_v3_intersect/wap.4dtv.v3.B.strict.snplist \
        trees/v3_4dtv/sites/B.4dtv.snplist
    cp -f ${v3_dir}/../06run_4dtv_v3_intersect/wap.4dtv.v3.D.strict.snplist \
        trees/v3_4dtv/sites/D.4dtv.snplist

    # --- index -----------------------------------------------------------
    { printf 'family\\tcohort\\tmarker_set\\ttips\\tsupport\\tsource_run\\n'
      printf 'wap/pruned\\tWAP 1999\\tf3 panel + LD prune\\t1999\\t5 Mb block bootstrap\\t20popstruct.genome\\n'
      printf 'wap/unpruned\\tWAP 1999\\tf3 panel, no prune\\t1999\\t5 Mb block bootstrap\\t20popstruct.genome\\n'
      printf 'wap_f3common/pruned\\tWAP 1999\\tf3 common + LD prune\\t1999\\t5 Mb block bootstrap\\t20popstruct.genome\\n'
      printf 'wap_f3common/unpruned\\tWAP 1999\\tf3 common, no prune\\t1999\\t5 Mb block bootstrap\\t20popstruct.genome\\n'
      printf 'wap_f3common/allmaf\\tWAP 1999\\tf3 common, all MAF\\t1999\\t5 Mb block bootstrap\\t20popstruct.genome\\n'
      printf 'wap_maf5/all\\tWAP 1999\\tmaf5 5,006,494 sites\\t1999\\t5 Mb block bootstrap\\t20popstruct.genome\\n'
      printf 'wap_maf5/window100kb\\tWAP 1999\\tmaf5, 1 SNP per 100 kb\\t1999\\t5 Mb block bootstrap\\t20popstruct.genome\\n'
      printf 'wap_maf5/iqtree_n10000\\tWAP 1999\\tmaf5, 10k sites\\t1999\\tIQ-TREE UFBoot 1000\\t20popstruct.genome\\n'
      printf 'v3_4dtv/A\\tv3 all (incl. 59 wild emmer, 236 tetraploid)\\t4DTv strict, A\\t5475\\t5 Mb block bootstrap x100\\t22popstruct.genome/08run\\n'
      printf 'v3_4dtv/B\\tv3 all (incl. 59 wild emmer, 236 tetraploid)\\t4DTv strict, B\\t5475\\t5 Mb block bootstrap x100\\t22popstruct.genome/08run\\n'
      printf 'v3_4dtv/D\\tv3 all (incl. 234 Ae. tauschii, 98 strangulata)\\t4DTv strict, D\\t5283\\t5 Mb block bootstrap x100\\t22popstruct.genome/08run\\n'
    } > trees/index.tsv

    echo "archived files: \$(find trees -type f | wc -l)"
    find trees -type f -printf '%P\\n' | sort
    """
}

workflow {
    if (!params.output_dir || !params.user_dir) {
        error 'publish_popstruct_trees: --output_dir and --user_dir are required.'
    }
    if (!params.v3_trees) {
        error 'publish_popstruct_trees: --v3_trees is required (08run_nj_4dtv_bootstrap).'
    }
    def stats = "${params.output_dir}/${params.job}/stats"
    archive_popstruct_trees(
        file("${stats}/popstruct_wap/info", checkIfExists: true),
        file("${stats}/popstruct_wap_f3common/info", checkIfExists: true),
        file("${stats}/popstruct_wap_maf5/info", checkIfExists: true),
        file(params.v3_trees, checkIfExists: true),
    )
}
