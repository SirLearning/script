nextflow.enable.dsl=2

/*
 * Is a low hom-SNP IBS caused by "same germplasm, different progeny" or by
 * "different germplasm"?
 *
 * hom-SNP IBS cannot tell those apart; IBS0 can. IBS0 is the proportion of
 * sites where one sample is hom-ref and the other hom-alt, which is ~0 for one
 * individual and ~0 for parent-offspring. Expressed against the median IBS0 of
 * unrelated pairs in the same matrices it separates:
 *   <= 0.10  same genotype (the sequencing-error floor)
 *   <= 0.75  first-degree relatives, i.e. full sibs / segregating progeny
 *   >  0.75  unrelated accessions
 *
 * The keep file must contain the cohort plus a random set of panel samples, so
 * the unrelated baseline is measured in the same variant context.
 *
 * Does not publish into stats/ck_remap_ibs. That tree keeps only the hom-SNP
 * heatmaps (2026-12-02). Pass another --out_mod to publish IBS0 figures.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/cohort_relatedness_classes.nf \
 *     -c .../nextflow.config \
 *     --user_dir /data/home/tusr1 --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --source_mod test_common_only --out_mod <mod> \
 *     --keep_file keep.ck_random.final.txt
 */

params.job = 'test_plink'
params.source_mod = 'test_common_only'
params.out_mod = null
params.pair_table = null
params.cohort_table = '/data/home/tusr1/git/DBone/src/main/resources/curation_dict/curation_germplasm_combine_sample_ck_remap.tsv'
params.keep_file = null
params.relatedness_prefix = 'ck_remap'
params.subgenomes = 'A,B,D'
params.bed_suffix = '_test.plink'
params.bfile_dir = null
params.bfile_prefix = null

process cohort_relatedness_classes {
    tag "relatedness classes: ${params.out_mod}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    label 'cpus_4'
    memory '16.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${params.out_mod}/info", mode: 'copy', pattern: "*relatedness*.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.out_mod}/plots", mode: 'copy', pattern: "*ibs_vs_ibs0*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.out_mod}/plots", mode: 'copy', pattern: "*ibs0_ratio*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.out_mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    path keep
    path pairs
    path cohort

    output:
    path("${params.relatedness_prefix}.relatedness_classes.tsv"), emit: classes
    path("${params.relatedness_prefix}.relatedness_baseline.tsv"), emit: baseline
    path("${params.relatedness_prefix}.relatedness_pairs.tsv"), emit: pairs_out
    path("${params.relatedness_prefix}.relatedness.th.tsv"), emit: thresholds
    path("*ibs_vs_ibs0*.png"), emit: scatter
    path("${params.relatedness_prefix}.ibs0_ratio.png"), emit: ratio_bar, optional: true
    path("${params.relatedness_prefix}.relatedness.log"), emit: log

    script:
    def prefix = params.relatedness_prefix
    def proc = params.bfile_dir ?: "${params.output_dir}/${params.job}/process/${params.source_mod}"
    def bfileStem = params.bfile_prefix ?: ""
    // `--bed_suffix ''` arrives as boolean true, so a boolean means "no suffix".
    def bedSuffix = (params.bed_suffix instanceof Boolean) ? "" : params.bed_suffix.toString()
    def subgenomes = params.subgenomes.toString().split(',').collect { it.trim() }.findAll { it }
    def sgShell = subgenomes.join(' ')
    def sgDict = subgenomes
        .collect { "'" + it + "': \"king." + it + ".kin0\"" }
        .join(', ')
    def sgPython = subgenomes.collect { "'" + it + "'" }.join(', ')
    """
    #!/usr/bin/env bash
    set -euo pipefail

    for SG in ${sgShell}; do
        plink2 --bfile "${proc}/${bfileStem}\${SG}${bedSuffix}" \\
            --keep "${keep}" \\
            --make-king-table \\
            --chr-set 45 no-xy no-mt \\
            --threads ${task.cpus} \\
            --out "king.\${SG}"
    done

    python - <<'PY_ANALYSE'
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    sys.stdout = open("${prefix}.relatedness.log", "w", buffering=1)
    sys.stderr = sys.stdout
    import pandas as pd
    from infra.utils.io import save_df_to_tsv, save_thresholds
    from genetics.genomics.sample.identity import (
        classify_relatedness,
        load_king_tables,
        plot_ibs0_ratio_by_class,
        plot_relatedness_vs_ibs,
        random_ibs0_baseline,
        relatedness_class_summary,
    )

    cohort = pd.read_csv("${cohort}", sep="\\t", dtype=str, keep_default_na=False)
    cohort_ids = set(cohort["dict_bam_iid"].astype(str))
    kin = load_king_tables({${sgDict}})
    baseline = random_ibs0_baseline(kin, cohort_ids)
    scored = classify_relatedness(kin, baseline, cohort_ids)
    summary = relatedness_class_summary(scored, cohort_ids)

    pairs = pd.read_csv("${pairs}", sep="\\t")
    save_df_to_tsv(baseline, "${prefix}.relatedness_baseline.tsv", float_format="%.6g")
    save_df_to_tsv(summary, "${prefix}.relatedness_classes.tsv", float_format="%.6g")
    save_df_to_tsv(
        scored.loc[scored["in_cohort"]],
        "${prefix}.relatedness_pairs.tsv",
        float_format="%.6g",
    )
    plot_relatedness_vs_ibs(
        scored,
        pairs,
        "${prefix}",
        subgenomes=[${sgPython}],
    )
    plot_ibs0_ratio_by_class(summary, "${prefix}.ibs0_ratio.png")

    headline = {
        "cohort_samples": len(cohort_ids),
        "subgenomes": ",".join([${sgPython}]),
    }
    for row in baseline.itertuples(index=False):
        headline[f"{row.subgenome}_unrelated_IBS0"] = float(row.median_IBS0)
    for row in summary.itertuples(index=False):
        headline[f"{row.subgenome}_{row.relatedness_class}_n_pairs"] = int(row.n_pairs)
        headline[f"{row.subgenome}_{row.relatedness_class}_ibs0_ratio"] = float(
            row.median_ibs0_ratio
        )
    save_thresholds(headline, "${prefix}.relatedness.th.tsv")
    print(summary.to_string(index=False))
    PY_ANALYSE
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.out_mod) {
        error 'cohort_relatedness_classes: --output_dir, --job, and --out_mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'cohort_relatedness_classes: --user_dir and --src_dir are required'
    }
    if (!params.keep_file) {
        error 'cohort_relatedness_classes: --keep_file is required (cohort + random panel samples)'
    }
    if (params.out_mod?.toString() == 'ck_remap_ibs') {
        error 'cohort_relatedness_classes: stats/ck_remap_ibs keeps only hom-SNP heatmaps (2026-12-02). Distribution figures are stats/ck_remap_ibs_three_way.'
    }
    def table = params.pair_table
        ?: "${params.output_dir}/${params.job}/stats/${params.out_mod}/info/ck_remap.sample.cohort_ibs.pairs.tsv"
    def proc = params.bfile_dir ?: "${params.output_dir}/${params.job}/process/${params.source_mod}"
    def bfileStem = params.bfile_prefix ?: ""
    def bedSuffix = (params.bed_suffix instanceof Boolean) ? "" : params.bed_suffix.toString()
    def subgenomes = params.subgenomes.toString().split(',').collect { it.trim() }.findAll { it }
    subgenomes.each { sg ->
        file("${proc}/${bfileStem}${sg}${bedSuffix}.bed", checkIfExists: true)
    }
    cohort_relatedness_classes(
        file(params.keep_file, checkIfExists: true),
        file(table, checkIfExists: true),
        file(params.cohort_table, checkIfExists: true),
    )
}
