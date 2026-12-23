#!/usr/bin/env nextflow
/*
 * Publish the combine merge-gate design: the window `low` and the genome bar.
 *
 * Turns the published per-pair 1 Mb window scan into the figures and tables
 * that fix the two gates, per test set, and writes them beside the scan they
 * come from:
 *
 *   {job}/stats/{mod}/plots/  all.sample.combine_gate.window_ibs.{hist,vs_keep,near_one.hist,density_ratio,tail.hist,by_ncomp}.png
 *                             all.sample.combine_gate.ibs1_runs.{longest_bad.hist,operating_curve,floor_sweep}.png
 *                             all.sample.combine_gate.<rule>.ibs1_runs.{total,longest}_bad_mb.stacked*.png
 *                             all.sample.combine_gate.<label>.<rule>.three_gate.<ploidy>.view{1,2,3}.png
 *                             all.sample.combine_gate.<label>.<rule>.three_gate.<ploidy>.{total_bad_mb_vs_longest_bad_mb,total_bad_mb_vs_genome_worst,longest_bad_mb_vs_genome_worst}.png
 *                             all.sample.combine_gate.genome_ibs.<label>.<ploidy>{,.zoom}.png
 *                             all.sample.combine_gate.genome_ibs.<label>.watkins.png
 *                             all.sample.combine_gate.bar_tradeoff.png
 *                             all.sample.combine_gate.segment_rate.<label>.<N>Mb.png
 *   {job}/stats/{mod}/info/   all.sample.combine_gate.window_ibs_reference.tsv
 *                             all.sample.combine_gate.low_window_noise.tsv
 *                             all.sample.combine_gate.genome_ibs_summary.tsv
 *                             all.sample.combine_gate.genome_bar_sweep.tsv
 *                             all.sample.combine_gate.segment_rate.tsv
 *                             all.sample.combine_gate.<label>.<rule>.three_gate.<ploidy>.{grid,bins}.tsv
 *   stats/combine_gate_design was removed 2026-12-02. The cross-test-set
 *   AUC comparison is no longer published. Per-mod figures stay under
 *   {job}/stats/{mod}/{plots,info}/.
 *
 * The released merge decision is a reference overlay only: the design reads the
 * distributions (duplicate window noise, random-pair null, Watkins positives)
 * and never treats released True/False as ground truth.
 *
 * Launch from a vmap4 run folder (conda `run`):
 *   cd /data/home/tusr1/01projects/vmap4/18stats.genome/<NNrun_combine_gate_design>
 *   nextflow run .../subworkflows/tmp/combine_gate_design.nf \
 *     -c .../nextflow.config \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink \
 *     --gate_mods test_common_inter,test_common_only \
 *     --gate_labels inter,only \
 *     --gate_cache_dir $PWD/cache
 *
 * A restyle of one stage does not need the whole design: `--gate_judged_only`
 * re-renders the judged bad-share figures from the published per-pair table and
 * writes nothing else, and `--gate_three_only` does the same for the three-gate
 * panels.
 */

nextflow.enable.dsl=2

params.job = 'test_plink'
params.gate_mods = 'test_common_inter,test_common_only'
params.gate_labels = 'inter,only'
params.gate_pair_folder_dup = 'pair_plots_negctrl'
params.gate_pair_folder_fail = 'pair_plots'
params.gate_decisions = null
params.gate_ploidy_mod = 'test_common_only'
params.gate_metric = 'worst'
params.gate_lows = '0.99,0.98,0.97,0.96,0.95,0.94,0.93,0.92,0.90,0.88'
params.gate_min_runs = '5,10'
params.gate_bars = '0.990,0.992,0.994,0.995,0.996,0.997,0.998,0.999,0.9995'
params.gate_min_comp = 100
params.gate_min_sites = 500
params.gate_skip = 1
params.gate_min_covered = 0.5
params.gate_window_bins = 30
params.gate_genome_bins = 60
params.gate_zoom_xlim = '0.98,1.0'
params.gate_ratio_low_edge = 0.99
params.gate_ratio_band_width = 0.0005
// Genome bar / identical-window bridge per test set, aligned with --gate_mods.
params.gate_bridge_mins = '0.99,0.985'
params.gate_max_gap_windows = 1
params.gate_max_bad_grid = '2,3,5,8,10,15,20,30'
params.gate_max_n_bad_ge_2mb = 2
// Window IBS at or above which a window counts as continuous. Exactly 1.0 is
// the strict reading; a duplicate's non-identical windows sit near 0.989-0.992
// (p10 ~0.983), so 0.985 keeps ordinary site-level noise from breaking a run.
// Several values make the floor itself comparable across stages.
params.gate_good_floors = ''
// Mismatched homozygous sites allowed in a window for it to count as continuous.
// This is the resolution-free form of the window rule: the site error rate is
// a per-site quantity, so `<= k mismatches` means the same at 45 and 1000 sites,
// while an IBS floor silently loosens as the window gets denser.
params.gate_mismatch_caps = '0,1,2'
// Pairs whose per-window track is drawn (window_set:dup), one per --gate_track_mods.
params.gate_track_pairs = 'ABD_0108__ABD_0208'
params.gate_track_caps = '0,1'
params.gate_close_bad_gap_windows = 0
params.gate_track_cap_label = 'per-window rule'
params.gate_cache_dir = null
params.gate_prefix = 'all.sample.combine_gate'
// The three-gate view: total bad length vs longest bad block vs genome IBS, for
// the ploidies and mismatch caps that carry the decision.
params.gate_three_ploidies = 'AABBDD,AABB,AA,DD'
params.gate_three_rules = 'mismatch<=2,mismatch<=1'
params.gate_three_total_caps = '200, 300, 350, 400, 500, 600'
params.gate_three_longest_caps = '3, 5, 8, 10, 20, 50'
params.gate_three_bars = '0.985, 0.990, 0.994, 0.995, 0.996, 0.997'
// The one candidate gate drawn on every panel: planes in the 3-D view, guide
// lines in the 2-D projections, so all four panels cut the cloud identically.
params.gate_three_candidate_total = 400
// The longest ceiling is per ploidy, because the quantity is not comparable
// across ploidies. On `test_common_only` a hexaploid duplicate's only
// non-identical region is often one 6-20 Mb assembly or mapping block: at
// `total <= 400` and `pooled >= 0.996`, moving the ceiling from 5 to 8 Mb takes
// 281 merges + 8 keep-apart pairs to 304 + 8, i.e. 23 more duplicates for no
// extra keep-apart pair, and 20 Mb still costs nothing (326 + 8). A tetraploid
// pair, by contrast, never needs more than 5 Mb: 6 Mb buys one duplicate for two
// keep-apart pairs, so `AABB` stays at 5. Diploids never reach 2 Mb at all.
params.gate_candidate_longest_by_ploidy = 'AABBDD=30,AABB=5,DD=2,AA=5'
// Fallback for a ploidy missing from the map above.
params.gate_three_candidate_longest = 5
// The bar is read on genome-wide identity, not on the worst subgenome: the
// minimum of three noisy numbers is supplied by whichever subgenome happens to
// be worst (B for 59 % of pairs on `only`, A for 64 % on `inter`), and on half
// the chromosomes a different subgenome is named worst for ~45 % of pairs.
// `pooled` is sum(n_match)/sum(n_comp) over every shared subgenome, which is
// the true site-weighted genome-wide identity and is stable across site sets
// (r = 0.998 between the two test sets, against 0.82 for `worst`).
params.gate_three_genome_metric = 'pooled'
// Bar floor on the pooled metric. The 281 hexaploid pairs that clear the segment
// caps have pooled >= 0.99614, so a bar at 0.997 cuts into their own distribution
// and costs 28 merges to remove 8 borderline keep-apart pairs; 0.996 costs none
// while still rejecting 478 of the 489 keep-apart pairs on its own.
params.gate_three_candidate_bar = 0.996
// Both length axes are linear; each is windowed so the candidate cutoff stays
// readable, and pairs past the window are pooled at its edge with the count in
// the axis label. A window of 0 draws the full data range.
params.gate_three_display_total = 1000
params.gate_three_display_longest = 100
// Floor for the genome axis: the bar is read in the 0.99-1.0 band, and holding
// the full 0.17-1.0 span spends the axis on a region that never carries the
// decision. 0 draws the full range.
params.gate_three_display_genome_min = 0.9
// Relaxation study: which caps can be loosened, and what each move costs. It runs
// off the same per-pair table as the three-gate stage, so it is available in both
// the full and the --gate_three_only path; set false to skip it.
params.gate_relax = true
// Redraw only the three-gate panels from the per-pair tables already published
// by the identical-run stage. The stage is cheap and its inputs are immutable,
// so a threshold re-read does not need the whole design recomputed.
params.gate_three_only = false

// The adopted gate, per ploidy: `judged bad share <= cap AND longest <= cap AND
// genome bar >= bar`. The share replaces the **total** ceiling - it measures the
// same thing (bad length) on a fairer denominator - but the **longest block** is
// kept everywhere, because that is a different quantity: one contiguous stretch.
// A pair can clear a 3 % share and still carry a single 30-186 Mb block, which is
// a structural anomaly (mis-assigned subgenome, translocation) rather than the
// scattered noise the share averages over.
//   AABBDD 3 %   - on `only` with `longest <= 30` this returns 328 merges + 6
//                  keep-apart, the same as the share alone, so the block ceiling
//                  is a free structural net there. A 5 Mb ceiling would instead
//                  cost 47 duplicates for no precision gain.
//   AABB   3.5 % - its duplicates run 1.59-3.05 % and its keep-apart pairs start
//                  at 1.47 %, so the two interleave and only a loose share plus a
//                  tight block ceiling works: `longest <= 5` gives 6 + 10 against
//                  6 + 11 for the old total-based gate.
//   DD     0.5 % - duplicates at 0.00-0.03 % against keep-apart at 0.10 % and
//                  0.73 %; with `longest <= 2` this drops one false merge for
//                  free (3 + 1 against 3 + 2).
// `AA` is deliberately absent and never merges.
params.gate_candidate_share_by_ploidy = 'AABBDD=0.03,AABB=0.035,DD=0.005'
// Total ceiling for the ploidies that do not use the share (fallback when a
// ploidy is absent from the map above).
params.gate_candidate_total_by_ploidy = 'AA=400'
// Judged bad share: the bad length over the windows whose own site count cleared
// the threshold, rather than over the whole window span. A region with too few
// informative sites is in neither the numerator nor the denominator, so a
// low-coverage genome cannot look bad merely by being unscored. Published as a
// per-pair distribution plus the comparison against the span-based length, which
// is where the two metrics disagree.
params.gate_judged = true
params.gate_judged_ploidies = 'AABBDD,AABB,AA,DD'
params.gate_judged_rules = 'mismatch<=2'
// Run the judged bad-share stage alone: the three-gate panels, the relaxation
// sweep, the breadth study and the bar drilldown are all skipped, and only the
// judged figures and its sweep table are re-rendered from the published per-pair
// table. A restyle of that one stage does not need the rest of the design
// recomputed, and skipping it also keeps the other published figures untouched.
params.gate_judged_only = false
// One entry per adopted cap in --gate_candidate_share_by_ploidy must be here, or
// that cap is swept past without ever being marked as the candidate.
params.gate_judged_caps = '0.005,0.01,0.015,0.02,0.025,0.03,0.035,0.04,0.05'
// Optional candidate share (fraction, e.g. 0.03 = 3 %); empty draws no candidate
// line, only the caps where the verdict changes.
params.gate_judged_candidate_share = ''
params.gate_judged_display_pct = 20
params.gate_judged_bin_pct = 0.5
// The tighter zoom drawn with a linear count axis: 0-10 % covers the band the
// share cap would be chosen in, and on this frame the bar heights are counts.
params.gate_judged_zoom_pct = 10
// Leave the pairs above that ceiling out of the linear-count zoom instead of
// pooling them in the last bar. On `only` most pairs sit past 10 % (DD: 358 of
// 891 at `mismatch<=2`, more at the looser rules), so pooling makes one bar
// taller than the whole 0-10 % band and the y axis is fitted to it, which
// compresses the band this frame exists to resolve. The axis label and the title
// state how many pairs were left out, so the frame is still readable as a subset.
params.gate_judged_zoom_drop_outside = true
// Bin width for the two zoom frames. The share moves in steps of 1 / n_tested
// (~0.011 % at 12 400 hexaploid windows), so 0.1 % keeps about ten values per
// bar; the full frame keeps the coarser 0.5 % used by --gate_judged_bin_pct.
params.gate_judged_zoom_bin_pct = 0.1

// Bad breadth: how widely a pair's bad windows are spread, measured as the share
// of fixed-size genome regions that contain at least one bad window. Published
// because the question "could breadth be a gate" needs an artefact to point at.
// The residual frames restrict to the pairs the adopted v2 gate already accepts,
// which is the only subset where a new cap could matter - on the full population
// every candidate is dominated by pairs the other ceilings reject, so a cap
// fitted there would look far better than it is.
params.gate_breadth = true
params.gate_breadth_rule = 'mismatch<=2'
params.gate_breadth_ploidies = 'AABBDD,AABB,DD'
// Region sizes tabulated, and the subset drawn (drawing all of them makes 4x the
// figures for the same conclusion).
params.gate_breadth_regions = '5,10,20,50'
params.gate_breadth_plot_regions = '10'
// A window is bad when it fails the mismatch rule on its own.
params.gate_breadth_max_mismatch = 2
params.gate_breadth_caps = '5,10,15,20,25,30,40,60,80,100'
// The adopted v2 gate, used only to define the residual set.
params.gate_breadth_bar = 0.996
params.gate_breadth_longest_mb = 8
params.gate_breadth_total_mb = 400
// Optional adopted bad-share cap, drawn as a reference line on the scatter so the
// reader can see whether breadth would move that boundary. Empty draws none.
params.gate_breadth_candidate_share = ''

// Watkins high-coverage scan. Watkins-only pairs merge on curation, so no
// identical-run table covers them and they have no bad share, block length or
// per-window trace - only a whole-genome IBS an earlier table happened to
// publish. This stage scores them with the same window parameters as the
// published scan so their three gate quantities are comparable to every other
// pair's. `--gate_watkins_pairs_tsv` carries sample1/sample2 plus coverage1 and
// coverage2, so the depth filter needs no second table.
params.gate_watkins = true
params.gate_watkins_label = 'watkins_highcov'
// Both endpoints must reach this depth, not just the pair minimum: a pair with
// one thin sample is a measurement problem rather than an identity question.
params.gate_watkins_min_coverage = 1.0
// Window parameters that must match the published scan for the numbers to be
// comparable: 50 informative sites to score a window, and the `only` test set's
// bridge bar (0.985) for the bad-block chaining.
params.gate_watkins_min_hom = 50
params.gate_watkins_bridge_min = 0.985
params.gate_watkins_max_mismatch = 2
params.gate_watkins_subgenomes = 'A,B,D'
// The caps the scan is compared against. These are the v2 gate's own numbers.
params.gate_watkins_longest_mb = 8
params.gate_watkins_share = 0.03
// Where the pair list and the coverage columns come from.
// Which test set's bfiles to scan, and the pair list already carrying coverage
// (sample1, sample2, coverage1, coverage2). Built by the run-local driver from
// `combine_map.pair_decisions.tsv` (sources == Watkins) joined with the IPK/HZAU/
// Watkins pair table for coverage.
params.gate_watkins_mod = 'test_common_only'
params.gate_watkins_pairs_tsv = null
// Redraw the panels from an already published per-pair table instead of
// rescanning. `--gate_watkins_panel_source` is that table; the ~80 min window
// scan is skipped.
params.gate_watkins_panels_only = false
params.gate_watkins_panel_source = null
// Depth floor for the redrawn panels. The scan covers >= 1x; a higher floor
// subsets that table, so a second depth view costs seconds rather than the ~80 min
// scan. The suffix keeps both views published side by side.
params.gate_watkins_panel_coverage = 1.0
params.gate_watkins_panel_suffix = ''

// Bar-relaxation drilldown: name the pairs a lower genome bar would admit, and
// plot each one's published per-window hom-SNP IBS (per subgenome, plus the
// genome-wide pool). A sweep says the count moves by two; only the pair-level
// distributions say whether those two are duplicates. Runs off the pair bundles
// already under stats/<mod>/plots/pair_plots{,_negctrl}/, so it is cheap and
// available in both the full and the --gate_three_only path.
params.gate_drill = true
params.gate_drill_ploidies = 'AABBDD'
params.gate_drill_rule = 'mismatch<=2'
// The interval being probed: from the current bar down to the candidate
// relaxation. Pairs admitted by the lower value but not the higher one are the
// ones listed and plotted.
params.gate_drill_bar_from = 0.996
params.gate_drill_bar_to = 0.994
// Released merges and keep-apart pairs are published to different folders, and
// the per-pair table cannot tell which.
params.gate_drill_pair_folders = 'dup=pair_plots_negctrl,fail=pair_plots'


// Resolve the per-ploidy longest ceiling. Kept as script-level helpers rather
// than inline Groovy so both the three-gate and the relaxation stage read the
// same map - two copies would drift the moment one default changes.
def longestCandidateFor(String ploidy) {
    def spec = params.gate_candidate_longest_by_ploidy
    if (!spec) {
        return params.gate_three_candidate_longest
    }
    for (entry in spec.toString().split(',')) {
        def parts = entry.split('=')
        if (parts.size() == 2 && parts[0].trim() == ploidy) {
            return parts[1].trim()
        }
    }
    return params.gate_three_candidate_longest
}

// Look one ploidy up in a `key=value,key=value` map; null when absent.
def lookupPloidyParam(String spec, String ploidy) {
    if (!spec) {
        return null
    }
    for (entry in spec.toString().split(',')) {
        def parts = entry.split('=')
        if (parts.size() == 2 && parts[0].trim() == ploidy) {
            return parts[1].trim()
        }
    }
    return null
}

// True when this ploidy is gated on the judged share rather than the length caps.
def usesShareGate(String ploidy) {
    return lookupPloidyParam(params.gate_candidate_share_by_ploidy, ploidy) != null
}

// window_set -> published pair folder, as a Python dict literal.
def pairFolderMapLiteral() {
    def pairs = []
    for (entry in params.gate_drill_pair_folders.toString().split(',')) {
        def parts = entry.split('=')
        if (parts.size() == 2) {
            pairs << '"' + parts[0].trim() + '": "' + parts[1].trim() + '"'
        }
    }
    return '{' + pairs.join(', ') + '}'
}

// The same map as a Python dict literal, for the stage that iterates ploidies
// itself and so needs the whole table at once.
def longestCandidateMapLiteral() {
    def pairs = []
    for (entry in params.gate_candidate_longest_by_ploidy.toString().split(',')) {
        def parts = entry.split('=')
        if (parts.size() == 2) {
            pairs << '"' + parts[0].trim() + '": ' + parts[1].trim()
        }
    }
    return '{' + pairs.join(', ') + '}'
}

// An empty Groovy list interpolates as `[true]` inside a shell string, which
// Python then reads as the name `true`. Build the literal explicitly.
def list_arg(Object value) {
    // Nextflow turns an empty --flag '' into boolean true, so anything that is
    // not a non-empty string means "no entries".
    if (!(value instanceof CharSequence)) {
        return '[]'
    }
    def items = value.toString().split(',').collect { it.trim() }.findAll { it }
    return items.size() > 0 ? '[' + items.join(', ') + ']' : '[]'
}

def cache_arg(String stage, String mod) {
    return params.gate_cache_dir
        ? "'${params.gate_cache_dir}/${stage}.${mod}.bins.pkl'"
        : 'None'
}

/*
 * The per-pair bins are read straight from the published scan tree (thousands
 * of small files per test set). The two scan summaries are declared as inputs
 * so a regenerated scan invalidates the cache even though the bins are not
 * staged.
 */
process combine_gate_window {
    tag "window low: ${label}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '24.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/info", mode: 'copy', pattern: "*.tsv"

    input:
    tuple val(mod), val(label), val(bin_root), path(scan_summary), path(control_summary), path(design_module)

    output:
    path("${params.gate_prefix}.window_ibs.*.png"), emit: plots
    path("${params.gate_prefix}.window_ibs_reference.tsv"), emit: reference
    path("${params.gate_prefix}.low_window_noise.tsv"), emit: noise
    path("${params.gate_prefix}.window_ibs.density_ratio.tsv"), emit: density_ratio
    path("${params.gate_prefix}.window_ibs.crossover.tsv"), emit: crossover

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    from genetics.genomics.sample.combine_gate_design import write_window_gate_report

    write_window_gate_report(
        bin_root="${bin_root}",
        mod="${mod}",
        label="${label}",
        out_dir=".",
        prefix="${params.gate_prefix}",
        lows=[${params.gate_lows}],
        hist_bins=${params.gate_window_bins},
        ratio_low_edge=${params.gate_ratio_low_edge},
        ratio_band_width=${params.gate_ratio_band_width},
        cache_path=${cache_arg('window', mod)},
    )
    """
}

process combine_gate_genome {
    tag "genome bar: ${label}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '24.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/info", mode: 'copy', pattern: "*.tsv"

    input:
    tuple val(mod), val(label), val(bin_root), val(random_pairs), val(watkins_pairs), val(decisions), val(ploidy_samples), path(scan_summary), path(control_summary), path(design_module)

    output:
    path("${params.gate_prefix}.genome_ibs.*.png"), emit: plots
    path("${params.gate_prefix}.bar_tradeoff.png"), emit: tradeoff
    path("${params.gate_prefix}.bar_by_ploidy.*.png"), emit: by_ploidy_plots
    path("${params.gate_prefix}.genome_ibs_summary.tsv"), emit: summary
    path("${params.gate_prefix}.genome_bar_sweep.tsv"), emit: sweep
    path("${params.gate_prefix}.genome_bar_sweep.by_ploidy.tsv"), emit: sweep_by_ploidy
    path("${params.gate_prefix}.genome_ibs_values.*.tsv"), emit: values

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    from genetics.genomics.sample.combine_gate_design import write_genome_gate_report

    write_genome_gate_report(
        bin_root="${bin_root}",
        mod="${mod}",
        label="${label}",
        out_dir=".",
        random_pairs_tsv="${random_pairs}",
        decisions_tsv="${decisions}",
        ploidy_samples_tsv="${ploidy_samples}",
        watkins_pairs_tsv="${watkins_pairs}",
        bars=[${params.gate_bars}],
        metric="${params.gate_metric}",
        zoom_xlim=(${params.gate_zoom_xlim}),
        hist_bins=${params.gate_genome_bins},
        cache_path=${cache_arg('genome', mod)},
    )
    """
}

process combine_gate_segments {
    tag "segment rate: ${label}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '24.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/info", mode: 'copy', pattern: "*.tsv"

    input:
    tuple val(mod), val(label), val(bin_root), path(scan_summary), path(control_summary), path(design_module)

    output:
    path("${params.gate_prefix}.segment_rate.*.png"), emit: plots
    path("${params.gate_prefix}.segment_rate.tsv"), emit: table

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    from genetics.genomics.sample.combine_gate_design import write_segment_gate_report

    write_segment_gate_report(
        bin_root="${bin_root}",
        mod="${mod}",
        label="${label}",
        out_dir=".",
        lows=[${params.gate_lows}],
        min_runs=[${params.gate_min_runs}],
        min_comp=${params.gate_min_comp},
        min_sites=${params.gate_min_sites},
        skip=${params.gate_skip},
        min_covered=${params.gate_min_covered},
        cache_path=${cache_arg('segments', mod)},
    )
    """
}

/*
 * Identical-window chaining: no `low` threshold. Hom-SNP IBS is quantised by
 * 1 / n_comp (median 1 Mb window: ~130 sites, so 0.0077 steps), which is why
 * nothing sits between ~0.998 and 1.0. A window whose IBS is exactly 1.0 is
 * trusted whatever its site count; identical windows are chained across one
 * tolerated gap that must still reach the genome bar; the stretches left over
 * are the bad ones and only their longest length is judged.
 */
process combine_gate_ibs1 {
    tag "identical runs: ${label}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '24.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/info", mode: 'copy', pattern: "*.tsv"

    input:
    tuple val(mod), val(label), val(bridge_min), val(bin_root), val(decisions), val(ploidy_samples), path(scan_summary), path(control_summary), path(design_module)

    output:
    path("${params.gate_prefix}.ibs1_runs.*.png"), emit: plots
    path("${params.gate_prefix}.*.ibs1_runs.*.stacked*.png"), emit: stacked_plots
    path("${params.gate_prefix}.ibs1_runs.per_subgenome.tsv"), emit: per_subgenome
    // Carries mod/label so the three-gate stage can depend on this output
    // instead of re-reading the publish tree.
    tuple val(mod), val(label), path("${params.gate_prefix}.ibs1_runs.per_pair.tsv"), emit: per_pair
    path("${params.gate_prefix}.ibs1_runs.sweep.tsv"), emit: sweep
    path("${params.gate_prefix}.ibs1_runs.summary.tsv"), emit: summary

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    from genetics.genomics.sample.combine_gate_design import write_identical_run_report

    write_identical_run_report(
        bin_root="${bin_root}",
        mod="${mod}",
        label="${label}",
        out_dir=".",
        bridge_min=${bridge_min},
        decisions_tsv="${decisions}",
        ploidy_samples_tsv="${ploidy_samples}",
        max_gap_windows=${params.gate_max_gap_windows},
        close_bad_gap_windows=${params.gate_close_bad_gap_windows},
        mismatch_caps=${list_arg(params.gate_mismatch_caps)},
        good_floors=${list_arg(params.gate_good_floors)},
        max_bad_grid=${list_arg(params.gate_max_bad_grid)},
        max_n_bad_ge_2mb=${params.gate_max_n_bad_ge_2mb},
        prefix="${params.gate_prefix}",
        cache_path=${cache_arg('ibs1', mod)},
    )
    """
}

/*
 * Per-window track of one reference pair: which windows the rule calls
 * continuous and where the bad stretches sit. Without the picture the gate reads
 * as a single number, and it is not obvious that a "failed" duplicate has one
 * concentrated block rather than scattered noise.
 */
process combine_gate_pair_track {
    tag "pair track: ${pair} @ ${params.gate_track_cap_label}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '16.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/info", mode: 'copy', pattern: "*.tsv"

    input:
    tuple val(mod), val(label), val(pair), val(cap), val(bridge_min), val(bin_root), path(scan_summary), path(control_summary), path(design_module)

    output:
    path("${params.gate_prefix}.cap*.pair_track.${pair}.*.png"), emit: plots
    path("${params.gate_prefix}.cap*.pair_track.${pair}.*.tsv"), emit: table

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    from genetics.genomics.sample.combine_gate_design import write_pair_window_track

    write_pair_window_track(
        bin_root="${bin_root}",
        pair="${pair}",
        window_set="dup",
        label="${label}",
        out_dir=".",
        bridge_min=${bridge_min},
        good_max_mismatch=${cap},
        prefix="${params.gate_prefix}.cap${cap}",
        cache_path=${cache_arg('track', mod)},
    )
    """
}

process combine_gate_compare {
    tag "test-set separation"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '32.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/combine_gate_design/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/combine_gate_design/info", mode: 'copy', pattern: "*.tsv"

    input:
    tuple val(entries), path(design_module)

    output:
    path("${params.gate_prefix}.test_set_separation.tsv"), emit: separation
    path("${params.gate_prefix}.test_set_bar_sweep.tsv"), emit: sweep
    path("${params.gate_prefix}.test_set_separation.png"), emit: plot

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    from genetics.genomics.sample.combine_gate_design import write_test_set_comparison

    write_test_set_comparison(
        entries=${entries},
        out_dir=".",
        decisions_tsv="${params.gate_decisions}",
        ploidy_samples_tsv="${params.gate_ploidy_samples}",
        metric="${params.gate_metric}",
        bars=[${params.gate_bars}],
        cache_dir=${params.gate_cache_dir ? "'" + params.gate_cache_dir + "/compare'" : 'None'},
    )
    """
}

process combine_gate_watkins {
    tag "watkins high-coverage scan: ${mod}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 8
    memory '48.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/info", mode: 'copy', pattern: "*.tsv"

    input:
    tuple val(mod), path(pairs_tsv), path(design_module)

    output:
    path("${params.gate_prefix}.watkins_highcov.*.png"), emit: plots, optional: true
    path("${params.gate_prefix}.watkins_highcov.*.tsv"), emit: tables

    script:
    def proc = "${params.output_dir}/${params.job}/process/${mod}"
    def subgenomes = params.gate_watkins_subgenomes.toString().split(',').collect { it.trim() }.findAll { it }
    // A Python dict literal, built outside the template so its braces never reach
    // the GString parser.
    def prefix_map = '{' + subgenomes.collect { sg ->
        "'" + sg + "': 'subsets/" + sg + ".watkins'"
    }.join(', ') + '}'
    """
    #!/usr/bin/env bash
    set -euo pipefail

    # Subset the bed to the samples the selected pairs actually use. The window
    # scan reads every SNP in the file, and the read cost scales with the sample
    # count in the bed, not with the number of pairs - so this is worth doing even
    # though windowed_hom_ibs would happily use the full bfile.
    python - <<'PY_PREPARE'
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    import pandas as pd
    from genetics.genomics.sample.combine_gate_design import prepare_cohort_scan_inputs

    pairs = pd.read_csv("${pairs_tsv}", sep="\\t", dtype=str, keep_default_na=False)
    prepare_cohort_scan_inputs(
        pairs,
        ".",
        min_coverage=${params.gate_watkins_min_coverage},
        subgenomes=[${subgenomes.collect { "'" + it + "'" }.join(', ')}],
    )
    PY_PREPARE

    mkdir -p subsets
    for SG in ${subgenomes.join(' ')}; do
        plink2 --bfile "${proc}/\${SG}_test.plink" \
            --keep "keep.\${SG}.txt" \
            --make-bed \
            --chr-set 45 no-xy no-mt \
            --threads ${task.cpus} \
            --out "subsets/\${SG}.watkins"
    done

    python - <<'PY_SCAN'
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    import pandas as pd
    from genetics.genomics.sample.combine_gate_design import coverage_filtered_scan_report

    pairs = pd.read_csv("cohort.pairs.tsv", sep="\t", dtype=str, keep_default_na=False)
    prefixes = ${prefix_map}
    coverage_filtered_scan_report(
        pairs,
        bed_prefixes=prefixes,
        label="${params.gate_watkins_label}",
        out_dir=".",
        prefix="${params.gate_prefix}.watkins_highcov",
        subgenomes=[${subgenomes.collect { "'" + it + "'" }.join(', ')}],
        min_coverage=${params.gate_watkins_min_coverage},
        min_hom=${params.gate_watkins_min_hom},
        good_max_mismatch=${params.gate_watkins_max_mismatch},
        bridge_min=${params.gate_watkins_bridge_min},
        candidate_bar=${params.gate_three_candidate_bar},
        candidate_longest_mb=${params.gate_watkins_longest_mb},
        candidate_share=${params.gate_watkins_share},
        genome_metric="${params.gate_three_genome_metric}",
    )
    PY_SCAN
    """
}

process combine_gate_watkins_panel {
    tag "watkins distribution panels: ${mod}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '8.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/info", mode: 'copy', pattern: "*.tsv"

    input:
    tuple val(mod), path(per_pair_tsv), path(design_module)

    output:
    path("*.png"), emit: plots
    path("*.quantiles.tsv"), emit: quantiles, optional: true

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    import pandas as pd
    from genetics.genomics.sample.combine_gate_design import cohort_gate_distribution_report

    # Redraw only. The scan behind this table reads every SNP in three bfiles and
    # is the expensive half; the panels are a projection of what it already wrote,
    # so a ceiling or axis change does not have to pay for it again.
    table = pd.read_csv("${per_pair_tsv}", sep="\\t")
    cohort_gate_distribution_report(
        table,
        label="${params.gate_watkins_label}",
        out_dir=".",
        prefix="${params.gate_prefix}.watkins_highcov",
        candidate_bar=${params.gate_three_candidate_bar},
        candidate_longest_mb=${params.gate_watkins_longest_mb},
        candidate_share=${params.gate_watkins_share},
        genome_metric="${params.gate_three_genome_metric}",
        min_coverage=${params.gate_watkins_panel_coverage},
        suffix="${params.gate_watkins_panel_suffix}",
    )
    """
}

process combine_gate_breadth {
    tag "bad breadth: ${label}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '24.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/info", mode: 'copy', pattern: "*.tsv"

    input:
    tuple val(mod), val(label), val(bin_root), path(per_pair), path(design_module)

    output:
    path("${params.gate_prefix}.${label}.bad_breadth.*.png"), emit: plots, optional: true
    path("${params.gate_prefix}.${label}.bad_breadth.*.tsv"), emit: tables

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    import pandas as pd
    from genetics.genomics.sample.combine_gate_design import (
        bad_breadth_report,
        load_window_bins,
    )

    # The 12 M-row window table is the expensive part; the cache is shared with
    # the identical-run stage so a threshold re-read never re-parses 891 pairs.
    bins = load_window_bins(
        "${bin_root}",
        cache_path=${params.gate_cache_dir ? "'" + params.gate_cache_dir + "/ibs1.${mod}.bins.pkl'" : 'None'},
    )
    pairs = pd.read_csv("${per_pair}", sep="\\t")
    bad_breadth_report(
        bins,
        pairs,
        label="${label}",
        rule="${params.gate_breadth_rule}",
        ploidies=[${params.gate_breadth_ploidies.split(',').collect { '"' + it.trim() + '"' }.join(', ')}],
        out_dir=".",
        prefix="${params.gate_prefix}.${label}",
        region_mbs=[${params.gate_breadth_regions}],
        plot_region_mbs=[${params.gate_breadth_plot_regions}],
        max_mismatch=${params.gate_breadth_max_mismatch},
        # The residual set is the adopted v2 gate, not the exploration candidates:
        # its whole purpose is "given what v2 already accepts, would a breadth cap
        # change anything", so it must use v2's own numbers.
        candidate_total_mb=${params.gate_breadth_total_mb},
        candidate_longest_mb=${params.gate_breadth_longest_mb},
        candidate_bar=${params.gate_breadth_bar},
        candidate_share=${params.gate_breadth_candidate_share ?: 'None'},
        caps=[${params.gate_breadth_caps}],
        genome_metric="${params.gate_three_genome_metric}",
    )
    """
}

process combine_gate_relax {
    tag "relaxation: ${label} ${ploidy} ${rule}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '16.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/info", mode: 'copy', pattern: "*.tsv"

    input:
    tuple val(mod), val(label), path(per_pair), val(ploidy), val(rule), val(rule_tag), path(design_module)

    output:
    // Optional: a ploidy with only one reference population left (e.g. AA, which
    // has no released merges at all) has nothing to compare, so no figure is
    // produced. The sweep table still is.
    path("${params.gate_prefix}.${label}.${rule_tag}.relaxation.*.png"), emit: plots, optional: true
    path("${params.gate_prefix}.${label}.${rule_tag}.relaxation.*.sweep.tsv"), emit: sweep, optional: true

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    import pandas as pd
    from genetics.genomics.sample.combine_gate_design import threshold_relaxation_report

    pairs = pd.read_csv("${per_pair}", sep="\\t")
    threshold_relaxation_report(
        pairs,
        label="${label}",
        out_dir=".",
        prefix="${params.gate_prefix}.${label}.${rule_tag}",
        rules=["${rule}"],
        ploidies=["${ploidy}"],
        candidate_total_mb=${params.gate_three_candidate_total},
        candidate_longest_mb=${params.gate_three_candidate_longest},
        candidate_longest_by_ploidy=${longestCandidateMapLiteral()},
        candidate_bar=${params.gate_three_candidate_bar},
        genome_metric="${params.gate_three_genome_metric}",
    )
    """
}

process combine_gate_judged {
    tag "judged bad share: ${label} ${ploidy} ${rule}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '8.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/info", mode: 'copy', pattern: "*.tsv"

    input:
    tuple val(mod), val(label), path(per_pair), val(ploidy), val(rule), val(rule_tag), path(design_module)

    output:
    path("${params.gate_prefix}.${label}.${rule_tag}.judged_bad_share.${ploidy}*.png"), emit: plots, optional: true

    path("${params.gate_prefix}.${label}.${rule_tag}.judged_bad_share.*.sweep.tsv"), emit: tables, optional: true

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    import pandas as pd
    from genetics.genomics.sample.combine_gate_design import judged_bad_share_report

    pairs = pd.read_csv("${per_pair}", sep="\\t")
    judged_bad_share_report(
        pairs,
        label="${label}",
        out_dir=".",
        prefix="${params.gate_prefix}.${label}.${rule_tag}",
        rules=["${rule}"],
        ploidies=["${ploidy}"],
        caps=[${params.gate_judged_caps}],
        candidate_total_mb=${params.gate_three_candidate_total},
        candidate_longest_mb=${longestCandidateFor(ploidy)},
        candidate_bar=${params.gate_three_candidate_bar},
        candidate_share=${lookupPloidyParam(params.gate_candidate_share_by_ploidy, ploidy) ?: (params.gate_judged_candidate_share ?: 'None')},
        share_is_gate=${usesShareGate(ploidy) ? 'True' : 'False'},
        genome_metric="${params.gate_three_genome_metric}",
        display_max_pct=${params.gate_judged_display_pct},
        bin_width_pct=${params.gate_judged_bin_pct},
        zoom_max_pct=${params.gate_judged_zoom_pct},
        zoom_bin_pct=${params.gate_judged_zoom_bin_pct},
        zoom_linear_drop_outside=${params.gate_judged_zoom_drop_outside ? 'True' : 'False'},
    )
    """
}

process combine_gate_drill {
    tag "bar drilldown: ${label} ${ploidy} ${rule}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '16.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/plots", mode: 'copy', pattern: "*.pair_ibs.*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/info", mode: 'copy', pattern: "*.tsv"

    input:
    tuple val(mod), val(label), path(per_pair), val(ploidy), val(rule), val(rule_tag), val(pair_root), path(design_module)

    output:
    path("${params.gate_prefix}.${label}.${rule_tag}.pair_ibs.*.png"), emit: plots, optional: true
    path("${params.gate_prefix}.${label}.${rule_tag}.bar_relax.*.tsv"), emit: tables, optional: true

    script:
    def folderMap = pairFolderMapLiteral()
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    import pandas as pd
    from genetics.genomics.sample.combine_gate_design import bar_relaxation_drilldown

    pairs = pd.read_csv("${per_pair}", sep="\\t")
    bar_relaxation_drilldown(
        pairs,
        label="${label}",
        ploidy="${ploidy}",
        rule="${rule}",
        pair_root="${pair_root}",
        pair_folders=${folderMap},
        out_dir=".",
        prefix="${params.gate_prefix}.${label}.${rule_tag}",
        candidate_total_mb=${params.gate_three_candidate_total},
        candidate_longest_mb=${longestCandidateFor(ploidy)},
        candidate_bar=${params.gate_drill_bar_from},
        relaxed_bar=${params.gate_drill_bar_to},
        genome_metric="${params.gate_three_genome_metric}",
    )
    """
}

process combine_gate_three {
    tag "three gate: ${label} ${ploidy} ${rule}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 2
    memory '16.GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/plots", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${mod}/info", mode: 'copy', pattern: "*.tsv"

    input:
    tuple val(mod), val(label), path(per_pair), val(ploidy), val(rule), val(rule_tag), path(design_module)

    output:
    path("${params.gate_prefix}.${label}.${rule_tag}.three_gate.${ploidy}.*.png"), emit: plots
    path("${params.gate_prefix}.${label}.${rule_tag}.three_gate.${ploidy}.*.tsv"), emit: tables

    script:
    """
    #!/usr/bin/env python
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    import pandas as pd
    from genetics.genomics.sample.combine_gate_design import three_gate_decision_report

    # The per-pair table is a process input (not a publish-tree path) so this
    # task depends on the identical-run stage instead of racing it.
    pairs = pd.read_csv("${per_pair}", sep="\\t")
    three_gate_decision_report(
        pairs,
        label="${label}",
        rule="${rule}",
        ploidy="${ploidy}",
        out_dir=".",
        prefix="${params.gate_prefix}.${label}.${rule_tag}",
        total_caps=[${params.gate_three_total_caps}],
        longest_caps=[${params.gate_three_longest_caps}],
        bars=[${params.gate_three_bars}],
        candidate_total_mb=${params.gate_three_candidate_total},
        candidate_longest_mb=${longestCandidateFor(ploidy)},
        candidate_bar=${params.gate_three_candidate_bar},
        candidate_share=${lookupPloidyParam(params.gate_candidate_share_by_ploidy, ploidy) ?: 'None'},
        genome_metric="${params.gate_three_genome_metric}",
        total_display_max_mb=${params.gate_three_display_total},
        longest_display_max_mb=${params.gate_three_display_longest},
        genome_display_min=${params.gate_three_display_genome_min},
    )
    """
}

workflow {
    if (!params.output_dir || !params.job) {
        error 'combine_gate_design: --output_dir and --job are required'
    }
    if (!params.user_dir || !params.src_dir) {
        error 'combine_gate_design: --user_dir and --src_dir are required'
    }
    if (!params.gate_decisions) {
        error 'combine_gate_design: --gate_decisions is required (combine_map.pair_decisions.tsv)'
    }
    if (!params.gate_ploidy_samples) {
        error 'combine_gate_design: --gate_ploidy_samples is required (ploidy_group_ibs.samples.tsv)'
    }

    def mods = params.gate_mods.toString().split(',').collect { it.trim() }.findAll { it }
    def labels = params.gate_labels.toString().split(',').collect { it.trim() }.findAll { it }
    if (mods.size() != labels.size()) {
        error "combine_gate_design: --gate_mods and --gate_labels need the same length (${mods.size()} vs ${labels.size()})"
    }
    def bridges = params.gate_bridge_mins.toString().split(',').collect { it.trim() }.findAll { it }
    if (bridges.size() != mods.size()) {
        error "combine_gate_design: --gate_bridge_mins needs one genome bar per --gate_mods entry (${bridges.size()} vs ${mods.size()})"
    }

    def items = []
    def entries = []
    def decisions = file(params.gate_decisions, checkIfExists: true)
    def ploidy_samples = file(params.gate_ploidy_samples, checkIfExists: true)
    // Declared as an input so editing the library invalidates the task: a task
    // hash covers input file contents, and without this a module change would be
    // hidden behind a cache hit.
    def design_lib = file("${params.src_dir}/python/genetics/genomics/sample/combine_gate_design.py", checkIfExists: true)

    // One item per test set. A process may only be instantiated once in a
    // workflow, so the per-mod values travel as channel items instead of being
    // written onto the global `params` inside a loop.
    mods.eachWithIndex { mod, index ->
        def label = labels[index]
        def base = "${params.output_dir}/${params.job}/stats/${mod}"
        def bin_root = "${base}/plots"
        items << [
            mod           : mod,
            label         : label,
            bridge_min    : bridges[index] as double,
            bin_root      : bin_root,
            summary       : file("${base}/info/all.sample.combine_low_ibs_segments.pair_summary.tsv", checkIfExists: true),
            control       : file("${base}/info/all.sample.combine_merged_control.pair_summary.tsv", checkIfExists: true),
            random_pairs  : "${base}/info/all.sample.identity.ploidy_group_ibs.pairs.tsv",
            watkins_pairs : "${base}/info/all.sample.combine_ibs_ipk_hzau_watkins.homsnp.pairs.tsv",
            decisions     : decisions.toString(),
            ploidy_samples: ploidy_samples.toString(),
        ]
        entries << "{'bin_root': '${bin_root}', 'mod': '${mod}', 'label': '${label}'}"
    }
    def items_ch = Channel.fromList(items)
    def three_ploidies = params.gate_three_ploidies.toString().split(',').collect { it.trim() }.findAll { it }
    def three_rules = params.gate_three_rules.toString().split(',').collect { it.trim() }.findAll { it }
    // `mismatch<=2` is not usable in a file name.
    def rule_tag = { String rule -> rule.replaceAll(/[^A-Za-z0-9]+/, '') }
    // One channel of (mod, label, per-pair table) shared by every per-pair stage
    // below. The two branches differ only in where the table comes from: the full
    // run forwards the identical-run stage, while a reuse run (--gate_three_only,
    // or --gate_judged_only on its own) reads the same table back from the publish
    // tree. It is built once, outside the three-gate guard, so the judged stage is
    // not tied to the three-gate grid.
    def reuse_published = params.gate_three_only || params.gate_judged_only
    def per_pair_ch = reuse_published
        ? Channel.fromList(
            items.collect { item ->
                [
                    item.mod,
                    item.label,
                    file("${params.output_dir}/${params.job}/stats/${item.mod}/info/${params.gate_prefix}.ibs1_runs.per_pair.tsv", checkIfExists: true),
                ]
            }
        )
        : combine_gate_ibs1.out.per_pair
    def three_ch = null
    if (!reuse_published) {
        combine_gate_window(
            items_ch.map { item -> [item.mod, item.label, item.bin_root, item.summary, item.control, design_lib] }
        )
        combine_gate_genome(
            items_ch.map { item ->
                [item.mod, item.label, item.bin_root, item.random_pairs, item.watkins_pairs,
                 item.decisions, item.ploidy_samples, item.summary, item.control, design_lib]
            }
        )
        combine_gate_segments(
            items_ch.map { item -> [item.mod, item.label, item.bin_root, item.summary, item.control, design_lib] }
        )
        combine_gate_ibs1(
            items_ch.map { item ->
                [item.mod, item.label, item.bridge_min, item.bin_root, item.decisions,
                 item.ploidy_samples, item.summary, item.control, design_lib]
            }
        )
    }

    if (three_ploidies && three_rules && !params.gate_judged_only) {
        // Expand every per-pair table over the ploidy / mismatch-cap grid. When
        // the design stages are skipped the same table is read back from the
        // publish tree, so the two branches differ only in where it comes from.
        def expand = { rows ->
            rows.flatMap { row ->
                def (mod, label, per_pair) = row
                def combos = []
                three_ploidies.each { ploidy ->
                    three_rules.each { rule ->
                        combos << [mod, label, per_pair, ploidy, rule, rule_tag(rule)]
                    }
                }
                return combos
            }
        }

        three_ch = expand(per_pair_ch)
        combine_gate_three(three_ch.map { combo -> combo + [design_lib] })
        if (params.gate_relax) {
            combine_gate_relax(three_ch.map { combo -> combo + [design_lib] })
        }
        if (params.gate_breadth) {
            // One task per test set, not per ploidy: the breadth table is computed
            // from the window bins once and then split by ploidy inside the task,
            // so splitting it per ploidy would re-read 12 M rows three times.
            def breadth_root = items.collectEntries { item -> [item.label, item.bin_root] }
            def breadth_ch = per_pair_ch.map { row ->
                def (mod, label, per_pair) = row
                [mod, label, breadth_root[label], per_pair]
            }
            combine_gate_breadth(breadth_ch.map { row -> row + [design_lib] })
        }
        if (params.gate_watkins_panels_only) {
            if (!params.gate_watkins_panel_source) {
                error 'combine_gate_design: --gate_watkins_panel_source is required when --gate_watkins_panels_only is true'
            }
            combine_gate_watkins_panel(
                Channel.fromList([
                    [params.gate_watkins_mod, file(params.gate_watkins_panel_source, checkIfExists: true), design_lib]
                ]).map { row -> [row[0], row[1], row[2]] }
            )
        }
        if (params.gate_watkins) {
            // The Watkins cohort has no published scan, so this stage builds one.
            // It runs against a single test set: the scan is computed from that
            // set's bfiles, so a second test set would produce a second, unrelated
            // set of windows rather than a comparison.
            if (!params.gate_watkins_pairs_tsv) {
                error 'combine_gate_design: --gate_watkins_pairs_tsv is required when --gate_watkins is true'
            }
            def watkins_ch = Channel.fromList([
                [params.gate_watkins_mod, file(params.gate_watkins_pairs_tsv, checkIfExists: true)]
            ])
            combine_gate_watkins(
                watkins_ch.map { row -> [row[0], row[1], design_lib] }
            )
        }
        if (params.gate_drill) {
            // The drilldown needs the published pair bundles, i.e. the plots root
            // of the same mod, so it is expanded from `items` rather than from the
            // per-pair-table channel.
            def drill_ploidies = params.gate_drill_ploidies.toString().split(',').collect { it.trim() }.findAll { it }
            def drill_rows = []
            items.each { item ->
                drill_ploidies.each { ploidy ->
                    drill_rows << [
                        item.mod, item.label,
                        file("${params.output_dir}/${params.job}/stats/${item.mod}/info/${params.gate_prefix}.ibs1_runs.per_pair.tsv", checkIfExists: true),
                        ploidy, params.gate_drill_rule,
                        rule_tag(params.gate_drill_rule), item.bin_root,
                    ]
                }
            }
            if (drill_rows) {
                combine_gate_drill(
                    Channel.fromList(drill_rows).map { row -> row + [design_lib] }
                )
            }
        }
    }

    // The judged bad-share stage only needs the per-pair table, so it is not tied
    // to the three-gate grid: its own ploidy / rule lists decide what is drawn,
    // and an empty --gate_three_ploidies leaves the panels above untouched.
    if (params.gate_judged) {
        def judged_ploidies = params.gate_judged_ploidies.toString().split(',').collect { it.trim() }.findAll { it }
        def judged_rules = params.gate_judged_rules.toString().split(',').collect { it.trim() }.findAll { it }
        if (judged_ploidies && judged_rules) {
            def judged_ch = per_pair_ch.flatMap { row ->
                def (mod, label, per_pair) = row
                def combos = []
                judged_ploidies.each { ploidy ->
                    judged_rules.each { rule ->
                        combos << [mod, label, per_pair, ploidy, rule, rule_tag(rule)]
                    }
                }
                return combos
            }
            combine_gate_judged(judged_ch.map { combo -> combo + [design_lib] })
        }
    }

    def track_pairs = params.gate_track_pairs.toString().split(',').collect { it.trim() }.findAll { it }
    def track_caps = params.gate_track_caps.toString().split(',').collect { it.trim() }.findAll { it }
    if (track_pairs && track_caps && !reuse_published) {
        // The track is drawn on the first test set only: it is an illustration of
        // the rule, not a second measurement of it.
        def first = items[0]
        def track_items = []
        track_pairs.each { pair ->
            track_caps.each { cap ->
                track_items << [
                    mod    : first.mod,
                    label  : first.label,
                    pair   : pair,
                    cap    : cap,
                    bridge : first.bridge_min,
                    bin_root: first.bin_root,
                    summary: first.summary,
                    control: first.control,
                ]
            }
        }
        combine_gate_pair_track(
            Channel.fromList(track_items).map { item ->
                [item.mod, item.label, item.pair, item.cap, item.bridge,
                 item.bin_root, item.summary, item.control, design_lib]
            }
        )
    }

    // stats/combine_gate_design was removed 2026-12-02. combine_gate_compare
    // is the only process that wrote that tree; per-mod gate figures stay.
}
