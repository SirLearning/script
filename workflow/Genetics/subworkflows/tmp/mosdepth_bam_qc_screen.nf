#!/usr/bin/env nextflow
/*
 * Screen every BAM in the cohort for depth-profile defects, from existing counts only.
 *
 * Two counts are combined, so no BAM is read:
 *   - mosdepth summary + global.dist under `00data/04depth` -> per-site depth distribution,
 *     from which the Fano factor (`var / mean`) tests whether depth is Poisson;
 *   - the frozen 1 Mb tables in params.mapq_1mb_dir -> spatial
 *     uniformity and MAPQ composition.
 *
 * Publishes the per-sample table, the flagged subset, a per-rule summary, one
 * window-depth distribution figure, and depth-versus-metric scatter panels.
 *
 * Launch from a vmap4 run folder and log the command in doc/progress/YYYY-MM-DD.md
 * (#### NF replay). Example:
 *   nextflow run .../subworkflows/tmp/mosdepth_bam_qc_screen.nf \
 *     -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job benchmark --mod popdep_bench \
 *     --depth_root /data/home/tusr1/01projects/vmap4/00data/04depth \
 *     --window_dir defaults to params.mapq_1mb_dir
 */

nextflow.enable.dsl=2

params.job = 'benchmark'
params.mod = 'popdep_bench'
params.publish_subdir = 'bam_quality_screen'
params.depth_root = "${params.home_dir}/00data/04depth"
params.window_dir = null
params.cohorts = '01A,02AB,03ABD,04D,05HZNU,06Nature,07S,08WAP,09Watkins,10new_D,11CAMP'
params.stem = 'bam_quality_screen'
params.highlight = 'P0255'
params.aneuploidy_summary = null
params.window_dist_samples = 'P0255,ABD_0315,CRR875549,ABD_0005,6-371'

process screen_bam_quality {
    tag "bam quality screen"

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    publishDir "${publish_base}/plots/${params.publish_subdir}", mode: 'copy', pattern: "*.png"
    publishDir "${publish_base}/info", mode: 'copy', pattern: "*.tsv"

    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 48
    memory '32.GB'
    errorStrategy 'terminate'

    output:
    path "*.tsv", emit: info
    path "*.png", emit: plots

    script:
    """
    #!/usr/bin/env python
    import sys

    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from pathlib import Path

    from genetics.genomics.variant.mosdepth_bam_qc_screen import (
        attach_window_dispersion,
        classify_samples,
        flag_bam_quality,
        load_aneuploidy_calls,
        plot_quality_screen,
        plot_window_depth_distribution,
        read_window_depths,
        screen_mosdepth_outputs,
        summarize_flags,
    )
    from infra.utils.io import save_df_to_tsv

    cohorts = tuple(c.strip() for c in "${params.cohorts}".split(',') if c.strip())
    raw = screen_mosdepth_outputs(
        "${params.depth_root}",
        cohorts,
        workers=${task.cpus},
    )
    print(f"mosdepth rows: {len(raw)}")

    window_dir = "${params.window_dir ?: params.mapq_1mb_dir}"
    if window_dir and Path(window_dir).is_dir():
        raw = attach_window_dispersion(raw, window_dir, workers=${task.cpus})
    else:
        print("No window table directory; window rules will not fire.")

    flagged = flag_bam_quality(raw)

    aneuploidy_path = "${params.aneuploidy_summary ?: ''}"
    if aneuploidy_path and Path(aneuploidy_path).exists():
        aneuploidy = load_aneuploidy_calls(aneuploidy_path)
        print(f"Independent aneuploidy calls loaded: {len(aneuploidy)}")
    else:
        aneuploidy = set()
        print("No aneuploidy summary supplied; every flagged sample renders as a poor sample.")
    flagged = classify_samples(flagged, aneuploidy)

    save_df_to_tsv(raw, "${params.stem}.all_samples.tsv")
    save_df_to_tsv(flagged, "${params.stem}.flagged.tsv")
    save_df_to_tsv(
        flagged[flagged["flag_count"] > 0].reset_index(drop=True),
        "${params.stem}.flagged_only.tsv",
    )
    save_df_to_tsv(summarize_flags(flagged), "${params.stem}.flag_summary.tsv")
    save_df_to_tsv(
        flagged["sample_class"].value_counts().rename_axis("sample_class").reset_index(name="n"),
        "${params.stem}.class_summary.tsv",
    )
    cohort_baseline = (
        raw.groupby("cohort")
        .agg(
            n=("sample", "size"),
            mean_depth_median=("genome_mean", "median"),
            fano_median=("fano_site_max", "median"),
            window_cv_median=("window_cv_max", "median"),
        )
        .reset_index()
    )
    save_df_to_tsv(cohort_baseline, "${params.stem}.cohort_baseline.tsv")

    plot_quality_screen(
        flagged,
        ".",
        "${params.stem}",
        highlight="${params.highlight}",
        aneuploidy=aneuploidy,
    )

    wanted = [s.strip() for s in "${params.window_dist_samples}".split(',') if s.strip()]
    samples = {}
    if window_dir and Path(window_dir).is_dir():
        for name in wanted:
            tsv = Path(window_dir) / f"{name}.mapq_depth_bin.tsv"
            if tsv.exists():
                values = read_window_depths(tsv)
                if values.size:
                    samples[name] = values
            else:
                print(f"window table missing for {name}, skipped in the distribution figure")
    if samples:
        plot_window_depth_distribution(
            samples,
            "${params.stem}.window_depth_distribution.png",
            highlight="${params.highlight}",
        )

    n_flag = int((flagged["flag_count"] > 0).sum())
    print(f"Screened {len(flagged)} samples; {n_flag} trip at least one rule.")
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'mosdepth_bam_qc_screen: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir) {
        error 'mosdepth_bam_qc_screen: --user_dir is required (Conda stats env)'
    }
    if (!params.depth_root) {
        error 'mosdepth_bam_qc_screen: --depth_root is required (e.g. 00data/04depth)'
    }
    if (params.aneuploidy_summary && !file(params.aneuploidy_summary).exists()) {
        error "mosdepth_bam_qc_screen: --aneuploidy_summary not found: ${params.aneuploidy_summary}"
    }
    screen_bam_quality()
}
