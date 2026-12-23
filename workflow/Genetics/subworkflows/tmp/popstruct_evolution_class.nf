#!/usr/bin/env nextflow
/*
 * Add the curated evolution class to an already-published cohort table.
 *
 * `evolution_classified` is a germplasm attribute, not a column of the original
 * WAP export, so the popstruct metadata tables published before this attribute was
 * used do not carry it. This entry joins it on from the merged germplasm export and
 * republishes the table under the same name, so the composite stage finds the
 * column without any code change.
 *
 * The join is tolerant on purpose and records how much it matched rather than
 * assuming full coverage: a sample resolves by its own name, by dropping a trailing
 * sequencing-library `A`, or through the trailing id of the merged taxon
 * (`ABD_0483_P0203A` -> `P0203A`). Unmatched rows stay empty and are counted in the
 * log.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/popstruct_evolution_class.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job popstruct --mod popstruct_wap \
 *     --meta_tsv .../stats/popstruct_wap/info/wap.sample.popstruct.meta.tsv \
 *     --germplasm_json /data/home/tusr1/01projects/vmap4/00data/07germplasm/anno_merged_layer2_germplasm.json \
 *     --user_dir /data/home/tusr1 --src_dir /data/home/tusr1/git/script/src
 */

nextflow.enable.dsl=2

params.job = 'popstruct'
params.mod = null
params.meta_tsv = null
params.germplasm_json = null

process add_evolution_class {
    tag "evolution class: ${params.mod}"
    label 'cpus_1'
    conda "${params.user_dir}/miniconda3/envs/stats"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.tsv"

    input:
    path meta_tsv
    path germplasm_json

    output:
    path meta_tsv.name, emit: meta
    path "evolution_class.log", emit: logs

    script:
    """
    #!/usr/bin/env python
    import json
    import sys

    sys.stdout = open("evolution_class.log", "w")
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from infra.utils.io import load_df_from_tsv, save_df_to_tsv
    from genetics.genomics.population.meta import add_evolution_class

    meta = load_df_from_tsv("${meta_tsv}")
    payload = json.loads(open("${germplasm_json}", encoding="utf-8").read())
    records = payload.get("germplasms") or payload.get("records") or payload
    print(f"germplasm records: {len(records)}")

    out = add_evolution_class(meta, records)
    save_df_to_tsv(out, "${meta_tsv.name}")
    for sample, value in out["evolution_classified"].value_counts().head(12).items():
        print(f"  {value:<42} {sample}")
    """
}

workflow {
    if (!params.output_dir || !params.mod || !params.meta_tsv || !params.germplasm_json) {
        error 'popstruct_evolution_class: --output_dir, --mod, --meta_tsv and --germplasm_json are required.'
    }
    add_evolution_class(
        file(params.meta_tsv, checkIfExists: true),
        file(params.germplasm_json, checkIfExists: true),
    )
}
