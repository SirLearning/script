#!/usr/bin/env nextflow
/*
 * Retired. stats/saturation_uncertainty was removed 2026-12-02.
 * The published saturation comparison is site_saturation_compare.nf
 * under stats/site_saturation_compare. genetics.genomics.variant.saturation_uncertainty
 * remains as a library; this entry no longer publishes.
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'saturation_uncertainty'
params.table_dir = null
// stem:label:total_samples, comma separated.
params.cohorts = null
params.annotate_sample_size = 2000

process publish_uncertainty {
    tag "saturation uncertainty: ${stem}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '8.GB'
    errorStrategy 'terminate'

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    publishDir "${publish_base}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${publish_base}/info", mode: 'copy', pattern: "*.tsv"
    publishDir "${publish_base}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(stem), val(label), val(total_samples)
    path analytic_tsv
    path permutations_tsv

    output:
    path "${stem}.tsv", emit: summary
    path "${stem}.n95.tsv", emit: n95
    path "${stem}.band.png", emit: band
    path "${stem}.cv.png", emit: cv
    path "${stem}.ratio.png", emit: ratio
    path "${stem}.publish.log", emit: logs

    script:
    """
    #!/usr/bin/env python
    import sys

    sys.stdout = open("${stem}.publish.log", "w", buffering=1)
    sys.stderr = sys.stdout
    sys.path.insert(0, "${params.src_dir}/python")

    import pandas as pd
    from genetics.genomics.variant.saturation_uncertainty import (
        run_saturation_uncertainty,
    )

    analytic = pd.read_csv("${analytic_tsv}", sep="\\t")
    per_perm = pd.read_csv("${permutations_tsv}", sep="\\t")
    stem_name = "${stem}"
    print(f"{stem_name}: {per_perm['perm'].nunique()} permutations, "
          f"{len(analytic)} sample sizes")

    run_saturation_uncertainty(
        analytic,
        per_perm,
        ".",
        stem="${stem}",
        label="${label}",
        total_samples=${total_samples},
        annotate_sample_size=${params.annotate_sample_size},
    )
    """
}

workflow {
    error 'saturation_uncertainty_publish is retired. stats/saturation_uncertainty was removed. Use site_saturation_compare.nf (--mod site_saturation_compare).'
}
