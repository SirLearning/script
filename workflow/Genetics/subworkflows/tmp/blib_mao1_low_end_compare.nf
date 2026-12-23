#!/usr/bin/env nextflow
/*
 * Compare the low end of the site-frequency spectrum between a FastCall3 blib
 * rerun without the MAO>1 filter (``--blib_MAO 1``) and the production set.
 *
 * Inputs are already-thinned pfiles, so this entry only runs ``plink2 --freq``
 * and the analysis, and republishes the MAO=1 pfile:
 *   --pfile_mao1  the thin pfile built from 04runScreens/rebuild/gen/VCF/chr002
 *   --pfile_mao2  the production-derived thin pfile (test_thin chr002.thin)
 *
 * Both carry the same 7,675 samples; the thin rates differ (MAO=1 at 0.01,
 * test_thin at 0.001), so only per-class fractions are compared.
 *
 * Launch from a vmap4 run folder; log in doc/progress/YYYY-MM-DD.md (#### NF replay).
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'test_rebuild_chr002'
params.pfile_mao1 = null
params.pfile_mao2 = null
params.label_mao1 = 'blib_MAO1'
params.label_mao2 = 'blib_MAO2'
params.freq_threads = 8
params.freq_memory_mb = 32000
params.compare_prefix = 'chr002.maf_mao1_vs_mao2'
params.compare_max_mc = 40
params.compare_max_maf = 0.01
params.compare_bins = 100
params.maf_vs_an_max = 0.01

process blib_mao1_low_end_compare {
    tag "blib MAO1 vs MAO2 low end: ${params.compare_prefix}"
    cpus params.freq_threads
    memory '32.GB'
    errorStrategy 'terminate'
    conda "${params.user_dir}/miniconda3/envs/stats"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}", mode: 'copy', pattern: "out/*"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/variant", mode: 'copy', pattern: "*.afreq"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.info.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/thresholds", mode: 'copy', pattern: "*.th.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple path(pgen1, stageAs: "${params.label_mao1}.pgen"), path(psam1, stageAs: "${params.label_mao1}.psam"), path(pvar1, stageAs: "${params.label_mao1}.pvar"), path(pgen2, stageAs: "${params.label_mao2}.pgen"), path(psam2, stageAs: "${params.label_mao2}.psam"), path(pvar2, stageAs: "${params.label_mao2}.pvar")

    output:
    path("out/${params.label_mao1}.*"), emit: pfile, optional: true
    path("*.png"), emit: plots
    path("*.afreq"), emit: afreq
    path("*.info.tsv"), emit: info
    path("*.th.tsv"), emit: th
    path("${params.compare_prefix}.log"), emit: logs

    script:
    """
    set -euo pipefail
    # Staged inputs are not eligible outputs, so copy the MAO=1 pfile to `out/`
    # for the publishDir step above.
    mkdir -p out
    cp -f ${params.label_mao1}.pgen ${params.label_mao1}.psam ${params.label_mao1}.pvar out/

    for label in ${params.label_mao1} ${params.label_mao2}; do
        plink2 --pfile \$label --freq \\
            --threads ${params.freq_threads} \\
            --memory ${params.freq_memory_mb} \\
            --out \$label
    done

    python - <<'PYEOF'
    import sys
    sys.stdout = open("${params.compare_prefix}.log", "w", buffering=1)
    sys.stderr = sys.stdout
    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.maf import (
        analyse_maf_distribution_from_afreqs,
        compare_maf_low_end,
        compare_minor_count_low_end,
    )

    labels = ['${params.label_mao1}', '${params.label_mao2}']
    afreqs = {label: f"{label}.afreq" for label in labels}

    for label in labels:
        print(f"[Info] MAF panels for {label}")
        analyse_maf_distribution_from_afreqs(
            [afreqs[label]], f"{label}.variant.maf", plot_maf_vs_an=True,
            maf_vs_an_max=${params.maf_vs_an_max},
        )
    print("[Info] MAF-vs-AN and MAC panels written per dataset")

    compare_minor_count_low_end(
        [(label, [afreqs[label]]) for label in labels],
        "${params.compare_prefix}",
        max_mc=${params.compare_max_mc},
        title_prefix='chr002 site-frequency low end: ',
    )
    compare_maf_low_end(
        [('chr002', [afreqs[labels[0]]], [afreqs[labels[1]]])],
        "${params.compare_prefix}.maf",
        maf_max=${params.compare_max_maf},
        bins=${params.compare_bins},
        merged_label='blib_MAO1',
        reference_label='blib_MAO2',
        title_prefix='chr002 ',
    )
    PYEOF
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'blib_mao1_low_end_compare: --output_dir, --job, and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'blib_mao1_low_end_compare: --user_dir and --src_dir are required'
    }
    if (!params.pfile_mao1 || !params.pfile_mao2) {
        error 'blib_mao1_low_end_compare: --pfile_mao1 and --pfile_mao2 are required'
    }

    def p1 = params.pfile_mao1
    def p2 = params.pfile_mao2

    blib_mao1_low_end_compare(
        Channel.value(tuple(
            file("${p1}.pgen", checkIfExists: true),
            file("${p1}.psam", checkIfExists: true),
            file("${p1}.pvar", checkIfExists: true),
            file("${p2}.pgen", checkIfExists: true),
            file("${p2}.psam", checkIfExists: true),
            file("${p2}.pvar", checkIfExists: true),
        ))
    )
}
