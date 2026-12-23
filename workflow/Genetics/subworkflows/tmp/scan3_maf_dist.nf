#!/usr/bin/env nextflow
/*
 * MAF distribution for the merged scan3 per-chromosome pfiles, mirroring the
 * test_thin variant MAF plots, plus a low-MAF comparison against test_thin.
 *
 * One PLINK2 ``--freq`` task per chromosome; the resulting afreq tables are
 * pooled per sub-genome in a single analysis task and summarised with the same
 * panels used by test_thin variant MAF stats:
 *   {sg}.variant.maf.dist.0.01.linear.png
 *   {sg}.variant.maf.dist.0.01.log.png
 *   {sg}.variant.maf.dist.0.05.linear.png
 *   {sg}.variant.maf.dist.0.5.log.png
 * plus ``{sg}.variant.maf.th.tsv``.
 *
 * The same task bins MAF 0-0.01 for scan3 and ``test_thin`` and draws a faceted
 * comparison per sub-genome, so the lowest-MAF "rise then fall" shape can be
 * checked directly:
 *   all.variant.maf.compare_0.01.png / .log.png / .info.tsv
 *
 * Launch from a vmap4 run folder; log in doc/progress/YYYY-MM-DD.md (#### NF replay).
 *   nextflow run .../subworkflows/tmp/scan3_maf_dist.nf \
 *     -c .../nextflow.config \
 *     --home_dir /data/home/tusr1/01projects/vmap4 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod test_merge_scan3
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'test_merge_scan3'
params.pfile_dir = null
params.pfile_suffix = 'final'
params.subgenomes = 'A:002,014,032,038 B:003,004,010,016,028 D:012,030,042'
params.chr_set = 42
params.freq_threads = 8
params.freq_memory_mb = 120000
params.freq_max_forks = 3
params.thin_afreq_dir = null
params.compare_max_maf = 0.01
params.maf_vs_an_max = 0.01
params.compare_bins = 100

process scan3_variant_freq {
    tag "scan3 afreq: ${sg} ${chr}"
    cpus params.freq_threads
    memory '150.GB'
    maxForks params.freq_max_forks
    errorStrategy 'retry'
    maxRetries 1
    conda "${params.user_dir}/miniconda3/envs/stats"

    input:
    tuple val(sg), val(chr), path(pgen), path(psam), path(pvar)

    output:
    tuple val(sg), val(chr), path("${sg}.${chr}.afreq"), emit: afreq

    script:
    """
    plink2 --freq \\
        --pfile ${chr}_${params.pfile_suffix} \\
        --chr-set ${params.chr_set} \\
        --threads ${params.freq_threads} \\
        --memory ${params.freq_memory_mb} \\
        --out ${sg}.${chr}
    """
}

process scan3_variant_maf_stats {
    tag "scan3 variant maf stats"
    cpus 2
    memory '150.GB'
    errorStrategy 'terminate'
    conda "${params.user_dir}/miniconda3/envs/stats"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.info.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/thresholds", mode: 'copy', pattern: "*.th.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    path(afreq_files)

    output:
    path("*.png"), emit: plots
    path("*.th.tsv"), emit: th
    path("*.info.tsv"), emit: info
    path("scan3.variant.maf.log"), emit: logs

    script:
    def afreq_lit = afreq_files*.name.collect { "'${it}'" }.join(', ')
    def compare_max = params.compare_max_maf
    def thin_dir = params.thin_afreq_dir
        ? params.thin_afreq_dir
        : "${params.output_dir}/${params.job}/process/test_thin/variant"
    """
    #!/usr/bin/env python
    import sys
    sys.stdout = open("scan3.variant.maf.log", "w", buffering=1)
    sys.stderr = sys.stdout
    sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.variant.maf import (
        analyse_maf_distribution_from_afreqs,
        compare_maf_low_end,
    )

    afreq_files = [${afreq_lit}]
    thin_dir = "${thin_dir}"
    by_subgenome = {}
    for name in afreq_files:
        sg = name.split('.')[0]
        by_subgenome.setdefault(sg, []).append(name)

    pairs = []
    for sg in sorted(by_subgenome):
        merged = sorted(by_subgenome[sg])
        print(f"[Info] {sg}: pooling {len(merged)} afreq tables -> {sg}.variant.maf")
        maf = analyse_maf_distribution_from_afreqs(
            merged, f"{sg}.variant.maf", plot_maf_vs_an=True,
            maf_vs_an_max=${params.maf_vs_an_max},
        )
        pairs.append((sg, maf, [f"{thin_dir}/{sg}.info.afreq"]))
    print("[Info] MAF-vs-AN and MAC panels written per sub-genome")

    compare_maf_low_end(
        pairs,
        "all.variant.maf.compare_${compare_max}",
        maf_max=${compare_max},
        bins=${params.compare_bins},
        merged_label='scan3_merged',
        reference_label='test_thin',
        title_prefix='scan3 merged vs test_thin: ',
    )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'scan3_maf_dist: --output_dir, --job, and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'scan3_maf_dist: --user_dir and --src_dir are required'
    }

    def pfile_dir = params.pfile_dir
        ? params.pfile_dir
        : "${params.output_dir}/${params.job}/process/${params.mod}"

    def thin_afreq_dir = params.thin_afreq_dir
        ? params.thin_afreq_dir
        : "${params.output_dir}/${params.job}/process/test_thin/variant"
    if (!file(thin_afreq_dir).exists()) {
        error "scan3_maf_dist: thin afreq directory not found: ${thin_afreq_dir}"
    }

    def rows = []
    params.subgenomes.toString().trim().split(/\s+/).each { block ->
        def parts = block.split(':')
        if (parts.size() != 2) {
            error "scan3_maf_dist: malformed subgenome block '${block}' (expected SG:chr,chr,...)"
        }
        def sg = parts[0].trim()
        parts[1].split(',').findAll { it.trim() }.each { code ->
            def chr = "chr${code.trim()}"
            rows << tuple(
                sg,
                chr,
                file("${pfile_dir}/${chr}_${params.pfile_suffix}.pgen", checkIfExists: true),
                file("${pfile_dir}/${chr}_${params.pfile_suffix}.psam", checkIfExists: true),
                file("${pfile_dir}/${chr}_${params.pfile_suffix}.pvar", checkIfExists: true),
            )
        }
    }

    scan3_variant_freq(Channel.from(rows))

    scan3_variant_freq.out.afreq
        .map { sg, chr, afreq -> afreq }
        .collect()
        .set { ch_afreq }

    scan3_variant_maf_stats(ch_afreq)
}
