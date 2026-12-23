#!/usr/bin/env nextflow
/*
 * Thin two chr002 VCFs to PLINK2 pfiles and compare the low end of the
 * site-frequency spectrum.
 *
 * Motivation: FastCall3 ``blib`` uses ``-c ${blib_MAO}`` (default 2), so sites
 * whose minor allele occurs only once never reach the scan step. A chr002 rerun
 * at ``--blib_MAO 1`` exists under 04runScreens/rebuild/gen/VCF. Both VCFs carry
 * the same 7,675 samples, so thinning them at the same rate isolates the blib
 * filter from sample and pipeline differences.
 *
 * Outputs (published under {output_dir}/{job}/process|stats/{mod}):
 *   process/{mod}/{label}.*.{pgen,psam,pvar}
 *   process/{mod}/variant/{label}.afreq
 *   stats/{mod}/plots/{label}.variant.maf.*.png        four MAF panels per label
 *   stats/{mod}/plots/{compare_prefix}.{png,log.png,x_count.png}
 *   stats/{mod}/info/{label}.variant.maf.th.tsv
 *   stats/{mod}/info/{compare_prefix}.info.tsv
 *   stats/{mod}/thresholds/{label}.variant.maf.th.tsv
 *
 * Launch from a vmap4 run folder; log in doc/progress/YYYY-MM-DD.md (#### NF replay).
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'test_rebuild_chr002'
params.vcf_mao1 = null
params.vcf_mao2 = null
params.label_mao1 = 'blib_MAO1'
params.label_mao2 = 'blib_MAO2'
params.thin_rate = 0.01
params.thin_seed = 20261116
params.thin_threads = 8
params.thin_memory_mb = 60000
params.thin_max_forks = 2
params.compare_prefix = 'chr002.maf_mao1_vs_mao2'
params.compare_max_mc = 40
params.compare_max_maf = 0.01
params.compare_bins = 100

process vcf_thin_to_pgen {
    tag "thin ${label}"
    cpus params.thin_threads
    memory "${params.thin_memory_mb}.MB"
    maxForks params.thin_max_forks
    errorStrategy 'retry'
    maxRetries 1
    conda "${params.user_dir}/miniconda3/envs/stats"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}", mode: 'copy', pattern: "${label}.*.{pgen,psam,pvar}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/variant", mode: 'copy', pattern: "${label}.afreq"

    input:
    tuple val(label), path(vcf)

    output:
    tuple val(label), path("${label}.pgen"), path("${label}.psam"), path("${label}.pvar"), path("${label}.afreq"), emit: pfile

    script:
    """
    set -euo pipefail
    plink2 --vcf ${vcf} \\
        --make-pgen \\
        --thin ${params.thin_rate} \\
        --seed ${params.thin_seed} \\
        --threads ${params.thin_threads} \\
        --memory ${params.thin_memory_mb} \\
        --out ${label}
    plink2 --pfile ${label} \\
        --freq \\
        --threads ${params.thin_threads} \\
        --memory ${params.thin_memory_mb} \\
        --out ${label}
    """
}

process maf_low_end_compare {
    tag "maf low end: ${params.label_mao1} vs ${params.label_mao2}"
    cpus 2
    memory '32.GB'
    errorStrategy 'terminate'
    conda "${params.user_dir}/miniconda3/envs/stats"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.info.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/thresholds", mode: 'copy', pattern: "*.th.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    path(afreqs)

    output:
    path("*.png"), emit: plots
    path("*.info.tsv"), emit: info
    path("*.th.tsv"), emit: th
    path("${params.compare_prefix}.log"), emit: logs

    script:
    def afreq_lit = afreqs*.name.collect { "'${it}'" }.join(', ')
    """
    #!/usr/bin/env python
    import sys
    sys.stdout = open("${params.compare_prefix}.log", "w", buffering=1)
    sys.stderr = sys.stdout
    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.maf import (
        analyse_maf_distribution_from_afreqs,
        compare_maf_low_end,
        compare_minor_count_low_end,
    )

    afreqs = {n.rsplit('.', 1)[0]: n for n in [${afreq_lit}]}
    print(f"[Info] afreq tables: {sorted(afreqs)}")

    labels = ['${params.label_mao1}', '${params.label_mao2}']
    for label in labels:
        if label not in afreqs:
            raise SystemExit(f"missing afreq for {label}: {sorted(afreqs)}")
        print(f"[Info] MAF panels for {label}")
        analyse_maf_distribution_from_afreqs([afreqs[label]], f"{label}.variant.maf")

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
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'rebuild_blib_mao1_thin: --output_dir, --job, and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'rebuild_blib_mao1_thin: --user_dir and --src_dir are required'
    }
    if (!params.vcf_mao1 || !params.vcf_mao2) {
        error 'rebuild_blib_mao1_thin: --vcf_mao1 and --vcf_mao2 are required'
    }

    Channel
        .from([
            tuple(params.label_mao1, file(params.vcf_mao1, checkIfExists: true)),
            tuple(params.label_mao2, file(params.vcf_mao2, checkIfExists: true)),
        ])
        .set { ch_vcf }

    vcf_thin_to_pgen(ch_vcf)

    vcf_thin_to_pgen.out.pfile
        .map { label, _pgen, _psam, _pvar, afreq -> afreq }
        .collect()
        .set { ch_afreq }

    maf_low_end_compare(ch_afreq)
}
