#!/usr/bin/env nextflow
/*
 * Republish the composite panels outside popstruct_wap_maf5 with the same red
 * branches on the eight tetraploid leaves. Strip sets match the published
 * figures: allmaf is biological_status and area_coarse; the other four also
 * keep taxonomy. Trees are each panel's own neighbour-joining support newick.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/popstruct_tetraploid_other_composites.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src
 */

nextflow.enable.dsl=2

params.f3_info = '/data1/dazheng_tusr1/vmap4.VCF.v1/popstruct/stats/popstruct_wap_f3common/info'
params.wap_info = '/data1/dazheng_tusr1/vmap4.VCF.v1/popstruct/stats/popstruct_wap/info'
params.map_level = 'country'

process plot_other_tetraploid_composites {
    tag "tetraploid branches on remaining composites"
    label 'cpus_2'
    cpus 2
    memory '32.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    stageInMode 'symlink'

    publishDir "${params.output_dir}/popstruct/stats/popstruct_wap_f3common/plots/k3",
        mode: 'copy', pattern: 'f3common/*.composite.k3.png',
        saveAs: { fn -> file(fn).name }
    publishDir "${params.output_dir}/popstruct/stats/popstruct_wap_f3common/plots/k8",
        mode: 'copy', pattern: 'f3common/*.composite.k8.png',
        saveAs: { fn -> file(fn).name }
    publishDir "${params.output_dir}/popstruct/stats/popstruct_wap/plots/k3",
        mode: 'copy', pattern: 'wap/*.composite.k3.png',
        saveAs: { fn -> file(fn).name }
    publishDir "${params.output_dir}/popstruct/stats/popstruct_wap/plots/k8",
        mode: 'copy', pattern: 'wap/*.composite.k8.png',
        saveAs: { fn -> file(fn).name }
    publishDir "${params.output_dir}/popstruct/stats/popstruct_wap_f3common/logs",
        mode: 'copy', pattern: 'tetraploid_other_composites.log'
    publishDir "${params.output_dir}/popstruct/stats/popstruct_wap/logs",
        mode: 'copy', pattern: 'tetraploid_other_composites.log'

    input:
    path f3_tree, stageAs: 'in_f3/nj.support.nwk'
    path f3_allmaf_tree, stageAs: 'in_f3/allmaf.nj.support.nwk'
    path f3_q3, stageAs: 'in_f3/k3.Q.tsv'
    path f3_clusters3, stageAs: 'in_f3/clusters.k3.tsv'
    path f3_q8, stageAs: 'in_f3/k8.Q.tsv'
    path f3_clusters8, stageAs: 'in_f3/clusters.k8.tsv'
    path f3_allmaf_q3, stageAs: 'in_f3/allmaf.k3.Q.tsv'
    path f3_allmaf_clusters3, stageAs: 'in_f3/allmaf.clusters.k3.tsv'
    path f3_meta, stageAs: 'in_f3/meta.tsv'
    path wap_tree, stageAs: 'in_wap/nj.support.nwk'
    path wap_q3, stageAs: 'in_wap/k3.Q.tsv'
    path wap_clusters3, stageAs: 'in_wap/clusters.k3.tsv'
    path wap_q8, stageAs: 'in_wap/k8.Q.tsv'
    path wap_clusters8, stageAs: 'in_wap/clusters.k8.tsv'
    path wap_meta, stageAs: 'in_wap/meta.tsv'
    path geo_centroids
    path geo_aliases
    path geo_polygons
    path geo_polygon_names
    path geo_world_areas
    path area_table

    output:
    path 'f3common/*.composite.k3.png', emit: f3_k3
    path 'f3common/*.composite.k8.png', emit: f3_k8
    path 'wap/*.composite.k3.png', emit: wap_k3
    path 'wap/*.composite.k8.png', emit: wap_k8
    path 'tetraploid_other_composites.log', emit: log

    script:
    """
    #!/usr/bin/env python
    import os
    import sys

    sys.setrecursionlimit(20000)
    sys.stdout = open("tetraploid_other_composites.log", "w")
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
    root = os.path.abspath(os.getcwd())

    def P(path):
        return path if os.path.isabs(path) else os.path.join(root, path)

    map_inputs = {
        "centroids": P("${geo_centroids}"),
        "aliases": P("${geo_aliases}"),
        "polygons": P("${geo_polygons}"),
        "world_areas": P("${geo_world_areas}"),
        "polygon_names": P("${geo_polygon_names}"),
    }
    area = P("${area_table}")

    def draw(folder, run_id, tree_nwk, q_table, cluster_table, meta_tsv, k, fields):
        os.makedirs(os.path.join(root, folder), exist_ok=True)
        os.chdir(os.path.join(root, folder))
        print(f"drawing {folder}/{run_id} K={k} fields={fields}")
        run_composite_figure(
            P(q_table),
            P(cluster_table),
            P(meta_tsv),
            P(tree_nwk),
            run_id,
            k=k,
            annotation_fields=tuple(f.strip() for f in fields.split(",") if f.strip()),
            max_levels=10,
            min_level_count=5,
            map_inputs=map_inputs,
            map_level="${params.map_level}",
            area_path=area,
            title="WAP population structure",
            highlight=highlight,
            highlight_label="Tetraploid",
        )
        os.chdir(root)

    strips = "biological_status,area_coarse"
    strips_tax = "biological_status,area_coarse,taxonomy"
    draw("f3common", "wap.wholegenome.allmaf", "${f3_allmaf_tree}", "${f3_allmaf_q3}", "${f3_allmaf_clusters3}", "${f3_meta}", 3, strips)
    draw("f3common", "wap.wholegenome", "${f3_tree}", "${f3_q3}", "${f3_clusters3}", "${f3_meta}", 3, strips_tax)
    draw("f3common", "wap.wholegenome", "${f3_tree}", "${f3_q8}", "${f3_clusters8}", "${f3_meta}", 8, strips_tax)
    draw("wap", "wap.wholegenome", "${wap_tree}", "${wap_q3}", "${wap_clusters3}", "${wap_meta}", 3, strips_tax)
    draw("wap", "wap.wholegenome", "${wap_tree}", "${wap_q8}", "${wap_clusters8}", "${wap_meta}", 8, strips_tax)
    """
}

workflow {
    if (!params.output_dir || !params.user_dir || !params.src_dir) {
        error 'popstruct_tetraploid_other_composites: --output_dir, --user_dir and --src_dir are required.'
    }
    def resource = "${params.src_dir}/resource/popstruct"
    def f3 = params.f3_info
    def wap = params.wap_info
    plot_other_tetraploid_composites(
        file("${f3}/wap.wholegenome.nj.support.nwk", checkIfExists: true),
        file("${f3}/wap.wholegenome.allmaf.nj.support.nwk", checkIfExists: true),
        file("${f3}/wap.wholegenome.admixture.k3.Q.tsv", checkIfExists: true),
        file("${f3}/wap.wholegenome.clusters.k3.tsv", checkIfExists: true),
        file("${f3}/wap.wholegenome.admixture.k8.Q.tsv", checkIfExists: true),
        file("${f3}/wap.wholegenome.clusters.k8.tsv", checkIfExists: true),
        file("${f3}/wap.wholegenome.allmaf.admixture.k3.Q.tsv", checkIfExists: true),
        file("${f3}/wap.wholegenome.allmaf.clusters.k3.tsv", checkIfExists: true),
        file("${f3}/wap.sample.popstruct.meta.tsv", checkIfExists: true),
        file("${wap}/wap.wholegenome.nj.support.nwk", checkIfExists: true),
        file("${wap}/wap.wholegenome.admixture.k3.Q.tsv", checkIfExists: true),
        file("${wap}/wap.wholegenome.clusters.k3.tsv", checkIfExists: true),
        file("${wap}/wap.wholegenome.admixture.k8.Q.tsv", checkIfExists: true),
        file("${wap}/wap.wholegenome.clusters.k8.tsv", checkIfExists: true),
        file("${wap}/wap.sample.popstruct.meta.tsv", checkIfExists: true),
        file("${resource}/geo_centroids.tsv", checkIfExists: true),
        file("${resource}/geo_aliases.tsv", checkIfExists: true),
        file("${resource}/ne_110m_admin_0_countries.geojson", checkIfExists: true),
        file("${resource}/ne_polygon_names.tsv", checkIfExists: true),
        file("${resource}/world_area_classification.tsv", checkIfExists: true),
        file("${resource}/area_classification.tsv", checkIfExists: true),
    )
}
