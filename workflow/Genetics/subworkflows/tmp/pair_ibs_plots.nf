#!/usr/bin/env nextflow
/*
 * Per-pair IBS plot bundles for every pair above a hom-SNP IBS threshold.
 *
 * Same figure set as the combine low-IBS track
 * (stats/<mod>/plots/pair_plots/<sample1>__<sample2>/), but driven by an
 * arbitrary published pair table instead of the failed-combine list, and
 * without the segment / hotspot analysis on top.
 *
 * Contents per pair folder: {A,B,D}.png (per-chromosome binned IBS),
 * bins.{A,B,D}.tsv and pair.summary.tsv.
 *
 * CK remap no longer publishes pair bundles. stats/ck_remap_ibs keeps only
 * the hom-SNP heatmaps, and stats/ck_remap_ibs_smoke was removed 2026-12-02.
 * This entry still publishes other cohorts, for example check_p0255_ibs.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/pair_ibs_plots.nf \
 *     -c .../nextflow.config \
 *     --user_dir /data/home/tusr1 --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --source_mod test_common_only --out_mod check_p0255_ibs \
 *     --pair_table .../stats/check_p0255_ibs/info/ibs_direct.pairs.tsv \
 *     --min_hom_ibs 0
 *
 * Negative controls: pairs below the threshold are added with --extra_pairs
 * (comma-separated sample1:sample2, optionally :PLOIDY). Their ploidy and score
 * are read from the same pair table. --extra_pairs_only skips the threshold
 * selection so only those pairs are plotted.
 *   --extra_pairs 'P0366:P1878A,P0366:P0037' --extra_pairs_only true \
 *   --pair_plot_dir pair_plots_negctrl
 *
 * Run-local bfile set instead of process/{source_mod}: pass --bfile_dir and,
 * when the files are not named <SG><bed_suffix>, --bfile_prefix. Example with
 * 18stats.genome/29run_check_p0255_ibs/bfile/sub_{A,B,D}:
 *   --bfile_dir /data/home/tusr1/01projects/vmap4/18stats.genome/29run_check_p0255_ibs/bfile \
 *   --bfile_prefix sub_ --bed_suffix '' --min_hom_ibs 0
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.source_mod = 'test_common_only'
params.out_mod = null
params.pair_table = null
params.min_hom_ibs = 0.95
params.bed_suffix = '_test.plink'
// Optional override of the bfile location and per-subgenome prefix. The default
// reads process/{source_mod}/{SG}_test.plink; a run-local bfile set (e.g. a
// 4-sample subset built outside the pipeline) passes a directory and a prefix
// such as "sub_" with an empty --bed_suffix.
params.bfile_dir = null
params.bfile_prefix = null
params.subgenomes = 'A,B,D'
params.window_bp = 1000000
params.min_hom = 10
params.bin_mb = 1.0
params.min_comp = 10
params.merge_cutoff = 0.999
params.low_max = 0.98
params.high_min = 0.995
params.pair_plot_dir = 'pair_plots'
params.pair_plot_prefix = 'pairs_hom_ibs_ge'
params.extra_pairs = ''
params.extra_pairs_only = false

process pair_ibs_plots {
    tag "pair IBS plots: ${params.out_mod} >= ${params.min_hom_ibs}"
    label 'cpus_4'
    memory '16.GB'
    errorStrategy 'terminate'
    conda "${params.user_dir}/miniconda3/envs/stats"
    publishDir "${params.output_dir}/${params.job}/stats/${params.out_mod}/plots", mode: 'copy', pattern: "${params.pair_plot_dir}/*/*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.out_mod}/plots", mode: 'copy', pattern: "${params.pair_plot_dir}/*/*.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.out_mod}/info", mode: 'copy', pattern: "${params.pair_plot_dir}.pair_summary.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.out_mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    path pair_table

    output:
    path "${params.pair_plot_dir}/*/*.png", emit: plots
    path "${params.pair_plot_dir}/*/*.tsv", emit: tables
    path "${params.pair_plot_dir}.pair_summary.tsv", emit: summary
    path "${params.pair_plot_dir}.log", emit: log

    script:
    def proc = params.bfile_dir ?: "${params.output_dir}/${params.job}/process/${params.source_mod}"
    def bfileStem = params.bfile_prefix ?: ""
    // `--bed_suffix ''` reaches params as boolean true, so a boolean means "no suffix".
    def bedSuffix = (params.bed_suffix instanceof Boolean) ? "" : params.bed_suffix.toString()
    def subgenomes = params.subgenomes.toString().split(',').collect { it.trim() }.findAll { it }
    def sgShell = subgenomes.join(' ')
    def sgDict = subgenomes.collect { "'" + it + "': \"" + it + ".pairs_subset\"" }.join(', ')
    def extraList = params.extra_pairs
        ? params.extra_pairs.toString().split(',').collect { it.trim() }.findAll { it }
        : []
    def extraPython = extraList.collect { "'" + it + "'" }.join(', ')
    """
    #!/usr/bin/env bash
    set -euo pipefail

    python - <<'PY_PREPARE'
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    from genetics.genomics.sample.combine_low_ibs_segments import prepare_pair_plot_inputs
    prepare_pair_plot_inputs(
        "${pair_table}",
        ".",
        min_hom_ibs=${params.min_hom_ibs},
        subgenomes=[${subgenomes.collect { "'" + it + "'" }.join(', ')}],
        extra_pairs=[${extraPython}],
        include_threshold=${params.extra_pairs_only ? 'False' : 'True'},
    )
    PY_PREPARE

    for SG in ${sgShell}; do
        plink2 --bfile "${proc}/${bfileStem}\${SG}${bedSuffix}" \\
            --keep "keep.\${SG}.txt" \\
            --make-bed \\
            --chr-set 45 no-xy no-mt \\
            --threads ${task.cpus} \\
            --out "\${SG}.pairs_subset"
    done

    python - <<'PY_PLOT'
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    sys.stdout = open("${params.pair_plot_dir}.log", "w", buffering=1)
    sys.stderr = sys.stdout
    from genetics.genomics.sample.combine_low_ibs_segments import run_pair_ibs_plots
    result = run_pair_ibs_plots(
        {${sgDict}},
        "analysis.pairs.tsv",
        "${params.pair_plot_dir}",
        window_bp=${params.window_bp},
        min_hom=${params.min_hom},
        bin_mb=${params.bin_mb},
        min_comp=${params.min_comp},
        merge_cutoff=${params.merge_cutoff},
        low_max=${params.low_max},
        high_min=${params.high_min},
    )
    print("Result:", result)
    PY_PLOT
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.out_mod) {
        error 'pair_ibs_plots: --output_dir, --job, and --out_mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'pair_ibs_plots: --user_dir and --src_dir are required'
    }
    def retiredOut = ['ck_remap_ibs', 'ck_remap_ibs_smoke', 'ck_remap_ibs_common_inter']
    if (retiredOut.contains(params.out_mod?.toString())) {
        error "pair_ibs_plots: stats/${params.out_mod} no longer receives pair plots (removed or heatmap-only since 2026-12-02). Live CK figures are cohort_pair_ibs_compare.nf heatmaps and cohort_combine_ibs_three_way.nf."
    }
    def table = params.pair_table
        ?: "${params.output_dir}/${params.job}/stats/${params.out_mod}/info/ck_remap.sample.cohort_ibs.pairs.tsv"
    def proc = params.bfile_dir ?: "${params.output_dir}/${params.job}/process/${params.source_mod}"
    def bfileStem = params.bfile_prefix ?: ""
    def bedSuffix = (params.bed_suffix instanceof Boolean) ? "" : params.bed_suffix.toString()
    def subgenomes = params.subgenomes.toString().split(',').collect { it.trim() }.findAll { it }
    subgenomes.each { sg ->
        file("${proc}/${bfileStem}${sg}${bedSuffix}.bed", checkIfExists: true)
        file("${proc}/${bfileStem}${sg}${bedSuffix}.bim", checkIfExists: true)
        file("${proc}/${bfileStem}${sg}${bedSuffix}.fam", checkIfExists: true)
    }
    pair_ibs_plots(file(table, checkIfExists: true))
}
