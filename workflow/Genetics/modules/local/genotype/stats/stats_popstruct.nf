nextflow.enable.dsl=2

/*
 * Population-structure figures.
 *
 * Consumes the PLINK2 eigenvector/eigenvalue pair written by
 * pca_popstruct_pfile plus the cohort metadata table from prepare_popstruct_meta,
 * and writes one PC1/PC2 panel per metadata colouring dimension. Plotting only:
 * no genotypes are read here.
 *
 * Launch: partial_router.nf --partial_task popstruct_structure --mod popstruct_wap
 */

process plot_popstruct_pca {
    tag "popstruct pca panels: ${id}"
    label 'cpus_2'
    cpus 4
    memory '16.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots/pca", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(id), path(eigenvec), path(eigenval)
    path meta_tsv
    val prefix
    val color_dimensions
    val max_categories

    output:
    path "*.png", emit: plots
    path "*.tsv", emit: info
    path "${prefix}.plot.log", emit: logs

    script:
    """
    #!/usr/bin/env python
    import sys

    sys.stdout = open("${prefix}.plot.log", "w")
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.population.structure import run_cohort_pca_panels

    run_cohort_pca_panels(
        "${eigenvec}",
        "${eigenval}",
        "${meta_tsv}",
        "${prefix}",
        dimensions=tuple(x.strip() for x in "${color_dimensions}".split(",") if x.strip()),
        max_categories=int("${max_categories}"),
    )
    """
}

/*
 * Cluster report from an ADMIXTURE K: hard assignment plus a confident/admixed
 * split, then the same clusters painted onto the PCA and the NJ tree.
 *
 * Plot-only. It reads the published Q table, eigenvec and newick, so no genotype
 * is recomputed and the report can be re-run for a different K in seconds.
 */
process report_popstruct_clusters {
    tag "popstruct clusters: ${id} K=${k}"
    label 'cpus_2'
    cpus 2
    memory '24.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots/k${k}", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    val id
    path q_table
    path meta_tsv
    path eigenvec
    path eigenval
    path tree_nwk
    val k
    val confident_threshold

    output:
    path "*.tsv", emit: info
    path "*.png", emit: plots
    path "${id}.clusters.k${k}.log", emit: logs

    script:
    """
    #!/usr/bin/env python
    import sys

    sys.stdout = open("${id}.clusters.k${k}.log", "w")
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.population.clusters import run_cluster_assignment
    from genetics.genomics.population.structure import run_cohort_pca_panels
    from genetics.genomics.population.tree_plot import plot_radial_tree

    paths = run_cluster_assignment(
        "${q_table}",
        "${meta_tsv}",
        "${id}",
        k=int("${k}"),
        confident_threshold=float("${confident_threshold}"),
    )
    clustered_meta = paths["meta"]
    cluster_table = paths["clusters"]

    # PCA panels by cluster: re-plot from the published eigenvec, no genotypes.
    run_cohort_pca_panels(
        "${eigenvec}",
        "${eigenval}",
        str(clustered_meta),
        "${id}.clusters.k${k}",
        dimensions=("admix_cluster", "admix_cluster_confident"),
        max_categories=int("${k}") + 1,
    )

    # Tree coloured by the same clusters. The K belongs in every output name:
    # without it a K=3 report overwrites the K=8 figures in the publish tree.
    plot_radial_tree(
        "${tree_nwk}",
        "${id}.nj.radial.clusters.k${k}.png",
        component_table=cluster_table,
        title="WAP NJ tree coloured by ADMIXTURE K=${k} cluster",
        tip_style="${params.popstruct_tree_tip_style}",
        tip_length_frac=float("${params.popstruct_tree_tip_length}"),
        tip_linewidth=float("${params.popstruct_tree_tip_linewidth}"),
        ring_linewidth=float("${params.popstruct_tree_ring_linewidth}"),
    )
    """
}

/*
 * Composite figure: ancestry bars, dendrogram and annotation strips in one panel.
 *
 * The layout follows Sansaloni et al. 2020 (Fig 1b): ancestry proportions on top,
 * the tree hanging below on the same leaf order, then categorical strips for the
 * ADMIXTURE cluster, biological status, country and province. Reading it in one
 * view is what shows whether an ancestry block coincides with a tree clade and
 * with a passport category.
 *
 * Plot-only: reads the published Q table, cluster table, metadata and newick.
 */
process report_popstruct_composite {
    tag "popstruct composite: ${id} K=${k}"
    label 'cpus_2'
    cpus 2
    memory '32.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots/k${k}", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    val id
    path q_table
    path cluster_table
    path meta_tsv
    path tree_nwk
    path geo_centroids
    path geo_aliases
    path geo_polygons
    path geo_polygon_names
    path geo_world_areas
    path area_table
    val k
    val annotation_fields
    val max_levels
    val min_level_count
    val map_level
    val with_map
    val with_area
    val branch_scale
    val tree_aspect

    output:
    path "${id}.composite.k${k}.png", emit: figure
    path "*.map.k${k}.png", emit: maps, optional: true
    path "*.tsv", emit: info
    path "${id}.composite.k${k}.log", emit: logs

    script:
    // Groovy booleans interpolate as `true`; Python needs True.
    def py_with_map = with_map ? 'True' : 'False'
    // branch_scale decides the dendrogram depth axis: 'length' is proportional to
    // the newick branch lengths (iTOL style), 'rank' draws every branch the same.
    def py_branch_scale = branch_scale ?: 'length'
    def area_block = with_area ? """        area_path="${area_table}",
""" : ''
    def map_block = with_map
        ? """        map_inputs={
            "centroids": "${geo_centroids}",
            "aliases": "${geo_aliases}",
            "polygons": "${geo_polygons}",
            "polygon_names": "${geo_polygon_names}",
            "world_areas": "${geo_world_areas}",
        },
        map_level="${map_level}",
"""
        : ''
    def standalone_block = with_map
        ? """
    # Standalone maps, in addition to the inset inside the composite: the inset is
    # small by necessity, and the Eurasia frame is where the cohort actually sits.
    from genetics.genomics.population.geo_map import run_ancestry_map

    for frame_tag, frame_extent, frame_size in (
        ("world", (-170.0, 180.0, -58.0, 78.0), (17.0, 9.0)),
        ("eurasia", (-15.0, 150.0, -5.0, 72.0), (15.0, 9.0)),
    ):
        run_ancestry_map(
            "${q_table}",
            "${meta_tsv}",
            "${geo_centroids}",
            "${geo_aliases}",
            "${geo_polygons}",
            # run_ancestry_map appends '.map.k<K>' itself, so pass the frame name only.
            f"${id}.{frame_tag}",
            k=int("${k}"),
            level="${map_level}",
            extent=frame_extent,
            figure_size=frame_size,
            write_table=False,
            area_path="${area_table}",
            polygon_names_path="${geo_polygon_names}",
            world_areas_path="${geo_world_areas}",
        )
"""
        : ''
    """
    #!/usr/bin/env python
    import sys

    sys.stdout = open("${id}.composite.k${k}.log", "w")
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.population.composite import run_composite_figure

    run_composite_figure(
        "${q_table}",
        "${cluster_table}",
        "${meta_tsv}",
        "${tree_nwk}",
        "${id}",
        k=int("${k}"),
        annotation_fields=tuple(
            f.strip() for f in "${annotation_fields}".split(",") if f.strip()
        ),
        max_levels=int("${max_levels}"),
        min_level_count=int("${min_level_count}"),
        branch_scale="${py_branch_scale}",
        tree_aspect=float("${tree_aspect}"),
${area_block}${map_block}    )
${standalone_block}    """
}
