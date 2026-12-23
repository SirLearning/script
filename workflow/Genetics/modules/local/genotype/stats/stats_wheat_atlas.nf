nextflow.enable.dsl=2

process WHEAT_ATLAS {
    tag 'v4 FastTree A/B/D K5+K10'
    cpus 1
    memory '3 GB'
    errorStrategy 'terminate'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/interactive",
        mode: 'copy', failOnError: true, pattern: 'v4.4dtv.fasttree.wheat_atlas.html'

    input:
    path metadata, stageAs: 'samples.tsv'
    path tree_a, stageAs: 'trees/A/full.nwk'
    path tree_b, stageAs: 'trees/B/full.nwk'
    path tree_d, stageAs: 'trees/D/full.nwk'
    path matrices, stageAs: 'composites/info/*'
    path k5, stageAs: 'composites/plots/k5/*'
    path k10, stageAs: 'composites/plots/k10/*'
    path pca_files, stageAs: 'pca/*'
    path template, stageAs: 'atlas.html'
    path resources, stageAs: 'resources'
    val python_root
    path atlas_source, stageAs: 'atlas_source.py'

    output:
    path 'v4.4dtv.fasttree.wheat_atlas.html', emit: html

    script:
    """
    #!/usr/bin/env python
    import os
    import sys
    from pathlib import Path

    for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[key] = "1"
    sys.path.insert(0, "${python_root}")
    from genetics.genomics.population.wheat_atlas import build_wheat_atlas

    build_wheat_atlas(
        metadata=Path("samples.tsv"), composites=Path("composites"), trees=Path("trees"),
        resources=Path("resources"), template_path=Path("atlas.html"),
        output=Path("v4.4dtv.fasttree.wheat_atlas.html"), expected_samples=5704,
        pca_dir=Path("pca"),
    )
    """
}
