#!/usr/bin/env nextflow
/*
 * Radial tree and composite panels for the published 10k IQ-TREE trial.
 *
 * Same drawing code and the same f3-common ancestry tables as the
 * wap.wholegenome.all neighbour-joining figures. The newick is
 * wap.wholegenome.n10000.iqtree.nwk. Output names carry that id, so the
 * published 5,006,494-site figures are left in place.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/publish_iqtree_figures.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job popstruct --mod popstruct_wap_maf5 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src
 */

nextflow.enable.dsl=2

params.job = 'popstruct'
params.mod = 'popstruct_wap_maf5'
params.run_id = 'wap.wholegenome.n10000.iqtree'
params.tree = '/data1/dazheng_tusr1/vmap4.VCF.v1/popstruct/stats/popstruct_wap_maf5/info/wap.wholegenome.n10000.iqtree.nwk'
params.f3_info = '/data1/dazheng_tusr1/vmap4.VCF.v1/popstruct/stats/popstruct_wap_f3common/info'
params.annotation_fields = 'biological_status,area_coarse'
params.map_level = 'country'

process plot_iqtree_figures {
    tag "iqtree figures: ${params.run_id}"
    label 'cpus_2'
    cpus 2
    memory '32.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    stageInMode 'symlink'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots/tree",
        mode: 'copy', pattern: '*.radial.png'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots/k3",
        mode: 'copy', pattern: '*.composite.k3.png'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots/k8",
        mode: 'copy', pattern: '*.composite.k8.png'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info",
        mode: 'copy', pattern: '*.tsv'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs",
        mode: 'copy', pattern: '*.log'

    input:
    val id
    path tree_nwk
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
    path "${id}.radial.png", emit: radial
    path "${id}.composite.k3.png", emit: composite_k3
    path "${id}.composite.k8.png", emit: composite_k8
    path '*.tsv', emit: tables
    path "${id}.figures.log", emit: log

    script:
    """
    #!/usr/bin/env python
    import sys

    sys.setrecursionlimit(20000)
    sys.stdout = open("${id}.figures.log", "w")
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.population.tree_plot import plot_radial_tree
    from genetics.genomics.population.composite import run_composite_figure

    plot_radial_tree(
        "${tree_nwk}",
        "${id}.radial.png",
        component_table="${q3}",
        title="WAP IQ-TREE (9,803 sites, GTR+ASC, no bootstrap)",
        tip_style="ring",
        tip_length_frac=0.045,
        tip_linewidth=0.9,
        ring_linewidth=24.0,
    )

    map_inputs = {
        "centroids": "${geo_centroids}",
        "aliases": "${geo_aliases}",
        "polygons": "${geo_polygons}",
        "polygon_names": "${geo_polygon_names}",
        "world_areas": "${geo_world_areas}",
    }
    fields = tuple(f.strip() for f in "${params.annotation_fields}".split(",") if f.strip())
    for k, q_table, cluster_table in (
        (3, "${q3}", "${clusters3}"),
        (8, "${q8}", "${clusters8}"),
    ):
        run_composite_figure(
            q_table,
            cluster_table,
            "${meta_tsv}",
            "${tree_nwk}",
            "${id}",
            k=k,
            annotation_fields=fields,
            max_levels=10,
            min_level_count=5,
            map_inputs=map_inputs,
            map_level="${params.map_level}",
            area_path="${area_table}",
            title=f"WAP IQ-TREE (9,803 sites, K={k})",
        )
    """
}

workflow {
    if (!params.output_dir || !params.user_dir || !params.src_dir) {
        error 'publish_iqtree_figures: --output_dir, --user_dir and --src_dir are required.'
    }
    def resource = "${params.src_dir}/resource/popstruct"
    def f3 = params.f3_info
    plot_iqtree_figures(
        params.run_id,
        file(params.tree, checkIfExists: true),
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
