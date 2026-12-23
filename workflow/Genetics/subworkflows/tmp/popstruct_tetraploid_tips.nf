#!/usr/bin/env nextflow
/*
 * Republish the maf5 composite panels with the branches to eight tetraploid
 * leaves drawn in one colour. The rest of the panel matches the published
 * figures: biological_status and area_coarse strips, country pies, K=3 and K=8,
 * for the 5,006,494-site NJ tree and the 10k IQ-TREE.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/popstruct_tetraploid_tips.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job popstruct --mod popstruct_wap_maf5 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src
 */

nextflow.enable.dsl=2

params.job = 'popstruct'
params.mod = 'popstruct_wap_maf5'
params.f3_info = '/data1/dazheng_tusr1/vmap4.VCF.v1/popstruct/stats/popstruct_wap_f3common/info'
params.maf5_info = '/data1/dazheng_tusr1/vmap4.VCF.v1/popstruct/stats/popstruct_wap_maf5/info'
params.annotation_fields = 'biological_status,area_coarse'
params.map_level = 'country'

process plot_tetraploid_composites {
    tag "tetraploid composite tips"
    label 'cpus_2'
    cpus 2
    memory '32.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots/k3",
        mode: 'copy', pattern: '*.composite.k3.png'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots/k8",
        mode: 'copy', pattern: '*.composite.k8.png'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs",
        mode: 'copy', pattern: '*.log'

    input:
    path nj_nwk
    path iqtree_nwk
    path q3
    path clusters3
    path q8
    path clusters8
    path meta_tsv
    path geo_centroids
    path geo_aliases
    path geo_polygons
    path geo_polygon_names
    path geo_world_areas
    path area_table

    output:
    path '*.composite.k3.png', emit: k3
    path '*.composite.k8.png', emit: k8
    path 'tetraploid_composite.log', emit: log

    script:
    """
    #!/usr/bin/env python
    import sys

    sys.setrecursionlimit(20000)
    sys.stdout = open("tetraploid_composite.log", "w")
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.population.composite import run_composite_figure

    highlight = {
        name: "#e10600"
        for name in (
            "P1499A", "P1508A", "P1567A", "P1568A",
            "P1581A", "P1613A", "P1828A", "P2029A",
        )
    }
    map_inputs = {
        "centroids": "${geo_centroids}",
        "aliases": "${geo_aliases}",
        "polygons": "${geo_polygons}",
        "polygon_names": "${geo_polygon_names}",
        "world_areas": "${geo_world_areas}",
    }
    fields = tuple(f.strip() for f in "${params.annotation_fields}".split(",") if f.strip())
    panels = (
        ("wap.wholegenome.all", "${nj_nwk}", "WAP population structure"),
        ("wap.wholegenome.n10000.iqtree", "${iqtree_nwk}", "iqtree"),
    )
    tables = {3: ("${q3}", "${clusters3}"), 8: ("${q8}", "${clusters8}")}
    for run_id, tree_nwk, kind in panels:
        for k, (q_table, cluster_table) in tables.items():
            if kind == "iqtree":
                title = f"WAP IQ-TREE (9,803 sites, K={k})"
            else:
                title = "WAP population structure"
            run_composite_figure(
                q_table,
                cluster_table,
                "${meta_tsv}",
                tree_nwk,
                run_id,
                k=k,
                annotation_fields=fields,
                max_levels=10,
                min_level_count=5,
                map_inputs=map_inputs,
                map_level="${params.map_level}",
                area_path="${area_table}",
                title=title,
                highlight=highlight,
                highlight_label="Tetraploid",
            )
    """
}

workflow {
    if (!params.output_dir || !params.user_dir || !params.src_dir) {
        error 'popstruct_tetraploid_tips: --output_dir, --user_dir and --src_dir are required.'
    }
    def resource = "${params.src_dir}/resource/popstruct"
    def f3 = params.f3_info
    def maf5 = params.maf5_info
    plot_tetraploid_composites(
        file("${maf5}/wap.wholegenome.all.nj.support.nwk", checkIfExists: true),
        file("${maf5}/wap.wholegenome.n10000.iqtree.nwk", checkIfExists: true),
        file("${f3}/wap.wholegenome.admixture.k3.Q.tsv", checkIfExists: true),
        file("${f3}/wap.wholegenome.clusters.k3.tsv", checkIfExists: true),
        file("${f3}/wap.wholegenome.admixture.k8.Q.tsv", checkIfExists: true),
        file("${f3}/wap.wholegenome.clusters.k8.tsv", checkIfExists: true),
        file("${f3}/wap.sample.popstruct.meta.tsv", checkIfExists: true),
        file("${resource}/geo_centroids.tsv", checkIfExists: true),
        file("${resource}/geo_aliases.tsv", checkIfExists: true),
        file("${resource}/ne_110m_admin_0_countries.geojson", checkIfExists: true),
        file("${resource}/ne_polygon_names.tsv", checkIfExists: true),
        file("${resource}/world_area_classification.tsv", checkIfExists: true),
        file("${resource}/area_classification.tsv", checkIfExists: true),
    )
}
