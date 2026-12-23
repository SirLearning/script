#!/usr/bin/env nextflow
/*
 * Population-structure check for the low-MAF shape on the merged scan3 pfiles.
 *
 * Hypothesis under test: population structure inflates missingness, missingness
 * inflates MAF for a fixed minor-allele count, and the inflated low end then
 * hides the true low-MAF class; ``test_hex`` would suffer because its Watkins
 * samples are largely unmerged, while ``test_wap`` (one population) would not.
 *
 * The scan3 pfiles already carry merged germplasm names (Watkins: 2,795 source
 * taxa -> 1,044 merged names), so subsetting them to the hexaploid panel and to
 * WAP alone gives a merge-controlled view of the same chromosomes.
 *
 * Processes:
 *   1. plink2 --freq --keep <keep> per (sub-genome, chromosome, subset)
 *   2. one analysis task: MAF panels per subset, an overlaid MAF histogram for
 *      scan3-all / scan3-hex / scan3-wap against test_hex / test_wap, the
 *      allele-count spectrum, and a MAF-by-allele-count-band panel that isolates
 *      the OBS_CT mixing effect.
 *
 * Launch from a vmap4 run folder; log in doc/progress/YYYY-MM-DD.md (#### NF replay).
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'test_scan3_hex_maf'
params.pfile_dir = null
params.pfile_suffix = 'final'
params.keep_dir = null
params.subgenomes = 'A:002,014,032,038'
params.subsets = 'all,hex,wap'
params.chr_set = 42
params.freq_threads = 8
params.freq_memory_mb = 120000
params.freq_max_forks = 3
params.reference_maf_info = null
params.hex_maf_info = null
params.wap_maf_info = null
params.compare_max_maf = 0.01
params.compare_bins = 100
params.compare_max_mc = 40
params.maf_vs_an_max = 0.01

process scan3_subset_freq {
    tag "scan3 freq: ${subset} ${sg} ${chr}"
    cpus params.freq_threads
    memory '150.GB'
    maxForks params.freq_max_forks
    errorStrategy 'retry'
    maxRetries 1
    conda "${params.user_dir}/miniconda3/envs/stats"

    input:
    tuple val(subset), val(sg), val(chr), path(pgen), path(psam), path(pvar), path(keep)

    output:
    tuple val(subset), val(sg), val(chr), path("${subset}.${sg}.${chr}.afreq"), emit: afreq

    script:
    """
    plink2 --freq \\
        --pfile ${chr}_${params.pfile_suffix} \\
        --chr-set ${params.chr_set} \\
        --keep ${keep} \\
        --threads ${params.freq_threads} \\
        --memory ${params.freq_memory_mb} \\
        --out ${subset}.${sg}.${chr}
    """
}

process scan3_structure_maf_analysis {
    tag "scan3 structure MAF analysis"
    cpus 2
    memory '150.GB'
    errorStrategy 'terminate'
    conda "${params.user_dir}/miniconda3/envs/stats"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.info.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/thresholds", mode: 'copy', pattern: "*.th.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple path(afreqs), path(ref_hex, stageAs: 'ref_test_hex.maf.tsv'), path(ref_wap, stageAs: 'ref_test_wap.maf.tsv')

    output:
    path("*.png"), emit: plots
    path("*.info.tsv"), emit: info
    path("*.th.tsv"), emit: th
    path("scan3.structure_maf.log"), emit: logs

    script:
    def afreq_lit = afreqs*.name.collect { "'${it}'" }.join(', ')
    """
    #!/usr/bin/env python
    import sys
    sys.stdout = open("scan3.structure_maf.log", "w", buffering=1)
    sys.stderr = sys.stdout
    sys.path.insert(0, "${params.src_dir}/python")

    import numpy as np

    from genetics.genomics.variant.maf import (
        analyse_maf_distribution_from_afreqs,
        compare_maf_histograms,
        compare_minor_count_low_end,
        load_maf_obs_from_afreq,
        load_maf_obs_from_afreqs,
        maf_by_obs_ct_bands,
        plot_mac_panels_from_arrays,
        plot_maf_vs_an_scatter,
    )

    afreq_names = [${afreq_lit}]
    by_key = {}
    for name in afreq_names:
        subset, sg, _chr, _ext = name.split('.')
        by_key.setdefault((subset, sg), []).append(name)

    print("[Info] afreq groups: " + ", ".join(f"{k[0]}/{k[1]}={len(v)}" for k, v in sorted(by_key.items())))

    reference = {'test_hex': 'ref_test_hex.maf.tsv', 'test_wap': 'ref_test_wap.maf.tsv'}

    for sg in sorted({k[1] for k in by_key}):
        # 1. Allele-count summary plus MAF panels for the hex and WAP subsets.
        for subset in ('all', 'hex', 'wap'):
            key = (subset, sg)
            if key not in by_key:
                continue
            label = f"scan3_{subset}_{sg}"
            maf_arr, obs_arr = load_maf_obs_from_afreq(by_key[key][0])
            for extra in by_key[key][1:]:
                m2, o2 = load_maf_obs_from_afreq(extra)
                maf_arr = np.concatenate([maf_arr, m2])
                obs_arr = np.concatenate([obs_arr, o2])
            print(
                f"[Info] {label}: sites={maf_arr.size} "
                f"AN p1/p50/p99={[int(x) for x in np.percentile(obs_arr, [1, 50, 99])]} "
                f"AN_max={int(obs_arr.max())}"
            )
            if subset in ('hex', 'wap'):
                analyse_maf_distribution_from_afreqs(
                    by_key[key], f"{label}.variant.maf", plot_maf_vs_an=True,
                    maf_vs_an_max=${params.maf_vs_an_max},
                )
        # Reference sets (published .variant.maf.info.tsv) get the same companions.
        for label, path in reference.items():
            print(f"[Info] MAF-vs-AN and MAC panels for reference {label}")
            plot_maf_vs_an_scatter([path], f"{label}.variant.maf")
            ref_maf, ref_obs = load_maf_obs_from_afreqs([path])
            plot_mac_panels_from_arrays(ref_maf, ref_obs, f"{label}.variant.maf")
        print(f"[Info] {sg}: MAF-vs-AN and MAC panels written for subsets and references")

        # 2. Overlaid low-MAF histograms: scan3 all / hex / wap plus references.
        datasets = []
        for subset in ('all', 'hex', 'wap'):
            key = (subset, sg)
            if key in by_key:
                datasets.append((f"scan3_{subset}", by_key[key]))
        for label, path in reference.items():
            datasets.append((label, [path]))
        if len(datasets) >= 2:
            compare_maf_histograms(
                datasets,
                f"{sg}.structure.maf.compare",
                maf_max=${params.compare_max_maf},
                bins=${params.compare_bins},
                title_prefix=f"{sg} subgenome: ",
            )
            compare_minor_count_low_end(
                datasets,
                f"{sg}.structure.mc.compare",
                max_mc=${params.compare_max_mc},
                title_prefix=f"{sg} subgenome: ",
            )

        # 3. Allele-count bands for the full and hex subsets (OBS_CT mixing effect).
        for subset in ('all', 'hex'):
            key = (subset, sg)
            if key in by_key:
                maf_by_obs_ct_bands(
                    by_key[key],
                    f"{sg}.{subset}.maf_by_an",
                    maf_max=${params.compare_max_maf},
                    bins=${params.compare_bins},
                )
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'scan3_hex_maf_structure: --output_dir, --job, and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'scan3_hex_maf_structure: --user_dir and --src_dir are required'
    }

    def pfile_dir = params.pfile_dir
        ? params.pfile_dir
        : "${params.output_dir}/${params.job}/process/test_merge_scan3"
    def keep_dir = params.keep_dir
        ? params.keep_dir
        : "${params.home_dir}/18stats.genome/21run_scan3_hex_maf_structure"
    def subsets = params.subsets.toString().split(',').collect { it.trim() }.findAll { it }

    def rows = []
    params.subgenomes.toString().trim().split(/\s+/).each { block ->
        def parts = block.split(':')
        if (parts.size() != 2) {
            error "scan3_hex_maf_structure: malformed subgenome block '${block}'"
        }
        def sg = parts[0].trim()
        parts[1].split(',').findAll { it.trim() }.each { code ->
            def chr = "chr${code.trim()}"
            subsets.each { subset ->
                rows << tuple(
                    subset,
                    sg,
                    chr,
                    file("${pfile_dir}/${chr}_${params.pfile_suffix}.pgen", checkIfExists: true),
                    file("${pfile_dir}/${chr}_${params.pfile_suffix}.psam", checkIfExists: true),
                    file("${pfile_dir}/${chr}_${params.pfile_suffix}.pvar", checkIfExists: true),
                    file("${keep_dir}/${subset}.${sg}.keep", checkIfExists: true),
                )
            }
        }
    }

    scan3_subset_freq(Channel.from(rows))

    scan3_subset_freq.out.afreq
        .map { subset, sg, chr, afreq -> afreq }
        .collect()
        .map { afreqs ->
            tuple(
                afreqs,
                file(params.hex_maf_info, checkIfExists: true),
                file(params.wap_maf_info, checkIfExists: true),
            )
        }
        .set { ch_afreq }

    scan3_structure_maf_analysis(ch_afreq)
}
