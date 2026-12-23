#!/usr/bin/env nextflow
/*
 * Are the low-IBS positions of a failed combine-name pair one contiguous
 * region, or is the whole genome simply less similar?
 *
 * Scores every pair in the not-merged hom-IBS table window by window on the
 * same test_common_inter subgenome bfiles that produced the published hom-SNP
 * IBS, calls contiguous low-IBS runs, and separates a segmental drop (hybrid /
 * introgression signature) from genome-wide low similarity. High-IBS merged
 * pairs are scored as a negative control, and windows where many unrelated
 * pairs dip together are reported as a possible shared artefact.
 *
 * Launch from a vmap4 run folder (conda `run`, screen for long jobs):
 *   cd /data/home/tusr1/01projects/vmap4/18stats.genome/<NNrun_combine_low_ibs_segments>
 *   nextflow run .../subworkflows/tmp/combine_low_ibs_segments.nf \
 *     -c .../nextflow.config \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod test_common_inter
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.mod = 'test_common_inter'
params.bed_suffix = '_test.plink'
params.subgenomes = 'A,B,D'
params.combine_pair_decisions = '/data/home/tusr1/git/script/src/resource/sample_combine/combine_map.pair_decisions.tsv'
params.combine_map = '/data/home/tusr1/git/script/src/resource/sample_combine/combine_map.tsv'
params.combine_reference_pairs = null
params.combine_output_prefix = 'all.sample.combine_low_ibs_segments'
params.combine_window_bp = 1000000
// A 1 Mb window at 50 usable sites is 2 % per site, so 50 keeps one genotyping
// error from flipping the 0.98 call; --combine_min_mismatch adds the second
// guard (a low window must disagree at >= 2 homozygous sites).
params.combine_min_hom = 50
params.combine_min_mismatch = 2
params.combine_low_max = 0.98
params.combine_high_min = 0.995
params.combine_bg_max_frac = 0.1
params.combine_max_gap_windows = 1
params.combine_min_run_mb = 5.0
params.combine_min_segment_sites = 100
params.combine_min_tested_frac = 0.2
params.combine_min_high_frac = 0.5
params.combine_min_private_windows = 5
params.combine_track_pairs = ''
params.combine_track_bin_mb = 1.0
params.combine_track_all = false
params.combine_pair_set = 'map_unmerged'
// Restrict the pair universe to one ploidy class, e.g. AABBDD for the hexaploid
// library. Empty keeps every class.
params.combine_ploidy_filter = ''
// Negative controls live in their own folder so a review of the failed pairs is
// not mixed with the duplicates that DID merge.
params.combine_pair_plot_dir = 'pair_plots'
// A pair-set subset launch (extra_only / merged controls / all) must not write
// over the full scan tables in stats/<mod>/info, so it gets its own prefix.
// This has to be a local variable: Nextflow ignores a second `params.x = ...`
// assignment ("defined multiple times"), so mutating the param silently keeps
// the default prefix and a control run would clobber the full scan.
def combinePrefix = params.combine_output_prefix
if (combinePrefix == 'all.sample.combine_low_ibs_segments') {
    if (params.combine_pair_set == 'extra_only') {
        combinePrefix = 'all.sample.combine_extra_only'
    } else if (params.combine_pair_set == 'map_merged') {
        combinePrefix = 'all.sample.combine_merged_control'
    } else if (params.combine_pair_set == 'map_all') {
        combinePrefix = 'all.sample.combine_all_pairs'
    }
}
log.info "combine_low_ibs_segments: pair_set=${params.combine_pair_set} -> prefix ${combinePrefix}"

params.combine_samples = null
params.combine_hotspot_frac = 0.2
params.combine_min_hotspot_pairs = 5
params.combine_plot_top_n = 12
params.combine_merge_cutoff = 0.999

process combine_low_ibs_segments {
    tag "combine low-IBS segments: ${params.mod}"
    label 'cpus_8'
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 8
    memory '32.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', pattern: "${params.combine_pair_plot_dir}/*/*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots", mode: 'copy', pattern: "${params.combine_pair_plot_dir}/*/*.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    output:
    path("${combinePrefix}.pair_summary.tsv"), emit: pair_summary
    path("${combinePrefix}.class_summary.tsv"), emit: class_summary
    path("${combinePrefix}.segments.tsv"), emit: segments
    path("${combinePrefix}.private_low_windows.tsv"), emit: private_low_windows
    path("${combinePrefix}.hotspots.tsv"), emit: hotspots
    path("${combinePrefix}*.png"), emit: plots
    path("${params.combine_pair_plot_dir}/*/*.png"), emit: pair_plots_png
    path("${params.combine_pair_plot_dir}/*/*.tsv"), emit: pair_plots_tsv
    path("${combinePrefix}.log"), emit: logs

    script:
    def proc = "${params.output_dir}/${params.job}/process/${params.mod}"
    def subgenomes = params.subgenomes.toString().split(',').collect { it.trim() }.findAll { it }
    def reference = params.combine_reference_pairs ?: "${params.output_dir}/${params.job}/stats/${params.mod}/info/all.sample.combine_ibs.pairs.tsv"
    def samples_table = params.combine_samples ?: "${params.output_dir}/${params.job}/stats/${params.mod}/info/all.sample.identity.ploidy_group_ibs.samples.tsv"
    def sgShell = subgenomes.join(' ')
    def sgPython = subgenomes.collect { "'" + it + "'" }.join(', ')
    def sgDict = subgenomes.collect { "'" + it + "': \"" + it + ".pairs_subset\"" }.join(', ')
    def trackPairList = params.combine_track_pairs
        ? params.combine_track_pairs.toString().split(',').collect { it.trim() }.findAll { it }
        : []
    def trackPairPython = trackPairList.collect { "'" + it + "'" }.join(', ')
    def ploidyFilterList = params.combine_ploidy_filter
        ? params.combine_ploidy_filter.toString().split(',').collect { it.trim() }.findAll { it }
        : []
    def ploidyFilterPython = ploidyFilterList.collect { "'" + it + "'" }.join(', ')
    """
    #!/usr/bin/env bash
    set -euo pipefail

    python - <<'PY_PREPARE'
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    from genetics.genomics.sample.combine_low_ibs_segments import prepare_analysis_inputs
    prepare_analysis_inputs(
        decisions_path="${params.combine_pair_decisions}",
        reference_pairs_path="${reference}",
        workdir=".",
        subgenomes=[${sgPython}],
        extra_pairs=[${trackPairPython}],
        pair_set="${params.combine_pair_set}",
        ploidy_filter=[${ploidyFilterPython}],
        combine_map_path="${params.combine_map}",
        samples_path="${samples_table}",
    )
    PY_PREPARE

    for SG in ${sgShell}; do
        plink2 --bfile "${proc}/\${SG}${params.bed_suffix}" \\
            --keep "keep.\${SG}.txt" \\
            --make-bed \\
            --chr-set 45 no-xy no-mt \\
            --threads ${task.cpus} \\
            --out "\${SG}.pairs_subset"
    done

    python - <<'PY_ANALYSE'
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    sys.stdout = open("${combinePrefix}.log", "w", buffering=1)
    sys.stderr = sys.stdout
    from genetics.genomics.sample.combine_low_ibs_segments import run_combine_low_ibs_segments
    run_combine_low_ibs_segments(
        bed_prefixes={${sgDict}},
        pairs_table_path="analysis.pairs.tsv",
        output_prefix="${combinePrefix}",
        window_bp=${params.combine_window_bp},
        min_hom=${params.combine_min_hom},
        min_mismatch=${params.combine_min_mismatch},
        low_max=${params.combine_low_max},
        high_min=${params.combine_high_min},
        bg_max_frac=${params.combine_bg_max_frac},
        max_gap_windows=${params.combine_max_gap_windows},
        min_run_mb=${params.combine_min_run_mb},
        min_segment_sites=${params.combine_min_segment_sites},
        min_tested_frac=${params.combine_min_tested_frac},
        min_high_frac=${params.combine_min_high_frac},
        min_private_windows=${params.combine_min_private_windows},
        hotspot_frac=${params.combine_hotspot_frac},
        min_hotspot_pairs=${params.combine_min_hotspot_pairs},
        plot_top_n=${params.combine_plot_top_n},
        merge_cutoff=${params.combine_merge_cutoff},
        track_pairs=[${trackPairPython}],
        track_bin_mb=${params.combine_track_bin_mb},
        track_all=${params.combine_track_all ? 'True' : 'False'},
        pair_plot_dir="${params.combine_pair_plot_dir}",
    )
    PY_ANALYSE
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'combine_low_ibs_segments: --output_dir, --job, and --mod are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'combine_low_ibs_segments: --user_dir and --src_dir are required'
    }
    def proc = "${params.output_dir}/${params.job}/process/${params.mod}"
    def subgenomes = params.subgenomes.toString().split(',').collect { it.trim() }.findAll { it }
    subgenomes.each { sg ->
        def bed = file("${proc}/${sg}${params.bed_suffix}.bed", checkIfExists: true)
        def bim = file("${proc}/${sg}${params.bed_suffix}.bim", checkIfExists: true)
        def fam = file("${proc}/${sg}${params.bed_suffix}.fam", checkIfExists: true)
    }
    def reference = params.combine_reference_pairs ?: "${params.output_dir}/${params.job}/stats/${params.mod}/info/all.sample.combine_ibs.pairs.tsv"
    def samples_table = params.combine_samples ?: "${params.output_dir}/${params.job}/stats/${params.mod}/info/all.sample.identity.ploidy_group_ibs.samples.tsv"
    file(reference, checkIfExists: true)
    file(samples_table, checkIfExists: true)
    file(params.combine_pair_decisions, checkIfExists: true)
    if (params.combine_map) {
        file(params.combine_map, checkIfExists: true)
    }
    combine_low_ibs_segments()
}
