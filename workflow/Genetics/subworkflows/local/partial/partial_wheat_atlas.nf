nextflow.enable.dsl=2

include { WHEAT_ATLAS } from '../../../modules/local/genotype/stats/stats_wheat_atlas.nf'

// One complete cohort per invocation. Stage individual files so -resume sees
// changed tables, trees and PCA tables without hashing unrelated run directories.
workflow RUN_WHEAT_ATLAS {
    main:
    if (!params.output_dir || !params.job || !params.mod || !params.user_dir ||
        !params.tree_dir || !params.composite_dir) {
        error 'Wheat Atlas requires --output_dir, --job, --mod, --user_dir, --tree_dir and --composite_dir'
    }
    def src = file(params.src_dir ?: "${moduleDir}/../../../../../src", checkIfExists: true)
    def comp = file(params.composite_dir, checkIfExists: true)
    def meta = params.wheat_atlas_meta ?: "${comp.parent}/16run_v3_meta_refresh/info/v3.4dtv.sample.popstruct.meta.tsv"
    def pca_dir = params.wheat_atlas_pca_dir ?: "${comp.parent}/22run_v4_pca/info"
    def groups = ['A', 'B', 'D']
    def trees = groups.collect { sg ->
        file("${params.tree_dir}/trees/${sg}/${sg}.ml20k.support.nwk", checkIfExists: true)
    }
    def matrices = [5, 10].collectMany { k ->
        groups.collect { sg -> file("${comp}/info/${sg}.common.admixture.k${k}.Q.tsv", checkIfExists: true) }
    }
    def pca_files = groups.collectMany { sg ->
        [file("${pca_dir}/${sg}.pca.scores.tsv", checkIfExists: true),
         file("${pca_dir}/${sg}.pca.variance.tsv", checkIfExists: true)]
    }
    def tables = [5, 10].collect { k ->
        groups.collectMany { sg ->
            def stem = "${comp}/plots/k${k}/v4.4dtv.${sg}_fasttree"
            [file("${stem}.composite.k${k}.tips.tsv", checkIfExists: true),
             file("${stem}.map.k${k}.country.tsv", checkIfExists: true)]
        }
    }
    WHEAT_ATLAS(
        file(meta, checkIfExists: true), trees[0], trees[1], trees[2],
        matrices, tables[0], tables[1],
        pca_files,
        file("${src.parent}/scripts/wheat_browser.html", checkIfExists: true),
        file("${src}/resource/popstruct", checkIfExists: true),
        "${src}/python", file("${src}/python/genetics/genomics/population/wheat_atlas.py", checkIfExists: true)
    )

    emit:
    html = WHEAT_ATLAS.out.html
}
