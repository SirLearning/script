nextflow.enable.dsl=2

def mapqPublishBase() {
    "${params.output_dir}/${params.job}/stats/${params.mod}/info/mapq_check"
}

// Plot subfolder under stats/<mod>/plots. Defaults to the long-standing
// mapq_check tree; partial runs that only draw clean samples point it at a
// sibling folder (e.g. normal_check) without touching the main figure set.
def mapqPlotSubdir() {
    params.mapq_plots_subdir ?: 'mapq_check'
}

process bam_mapq_depth_bin_sample {
    tag "${sample}"
    cpus 2
    memory '2 GB'
    publishDir "${mapqPublishBase()}", mode: 'copy', pattern: "*.mapq_depth_bin.tsv"
    publishDir "${mapqPublishBase()}", mode: 'copy', pattern: "*.mapq_depth.log"
    publishDir "${mapqPublishBase()}", mode: 'copy', pattern: "*.mapq_qc.tsv"
    conda "${params.user_dir}/miniconda3/envs/stats"

    input:
    tuple val(sample), path(bam)

    output:
    path("${sample}.mapq_depth_bin.tsv"), emit: tsv
    path("${sample}.mapq_depth.log"), emit: log
    path("${sample}.mapq_qc.tsv"), emit: qc

    script:
    def make_plots = params.mapq_plot ? 'True' : 'False'
    """
    #!/usr/bin/env python
    import sys

    sys.stdout = open("${sample}.mapq_depth.log", "w")
    sys.stderr = sys.stdout

    from genetics.germplasm.sample.bam_mapq_depth_bin import run_sample_mapq_depth_bins

    print("MAPQ-depth bin scan: sample=${sample}, bam=${bam}, plot=${make_plots}")
    tsv_path, plot_paths = run_sample_mapq_depth_bins(
        sample="${sample}",
        bam_path="${bam}",
        output_tsv="${sample}.mapq_depth_bin.tsv",
        plot_dir=".",
        bin_size_bp=${params.mapq_bin_size_bp ?: 1000000},
        samtools="${params.mapq_samtools ?: 'samtools'}",
        threads=${task.cpus},
        make_plots=${make_plots},
    )
    print(f"Wrote table {tsv_path} and {len(plot_paths)} plots")

    from genetics.germplasm.sample.bam_mapq_qc_gate import run_sample_qc

    qc = run_sample_qc(
        sample="${sample}",
        mapq_tsv=tsv_path,
        output_tsv="${sample}.mapq_qc.tsv",
        bam_path="${bam}",
        samtools="${params.mapq_samtools ?: 'samtools'}",
        threads=${task.cpus},
    )
    print(f"Wrote MAPQ QC gate row: flag={bool(qc['qc_flag'].iloc[0])}")
    """
}

process mapq_check_replot_sample {
    tag "${sample}"
    cpus 2
    memory '2 GB'
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots/${mapqPlotSubdir()}/${sample}", mode: 'copy', pattern: "*.png"
    conda "${params.user_dir}/miniconda3/envs/stats"

    input:
    tuple val(sample), path(tsv), val(coverage), val(abnormal_chr_list)

    output:
    path("*.png"), emit: plots

    script:
    """
    #!/usr/bin/env python
    from genetics.germplasm.sample.bam_mapq_depth_bin import replot_sample_mapq_depth_from_tsv

    _cov_raw = "${coverage}".strip()
    if _cov_raw.lower() in ("", "null", "none", "nan"):
        _coverage = None
    else:
        try:
            _coverage = float(_cov_raw)
        except ValueError:
            _coverage = None

    _abnormal_raw = "${abnormal_chr_list}".strip()
    _abnormal = None if _abnormal_raw.lower() in ("", "null", "none", "nan") else _abnormal_raw

    paths = replot_sample_mapq_depth_from_tsv(
        "${tsv}",
        ".",
        sample="${sample}",
        coverage=_coverage,
        abnormal_chr_list=_abnormal,
    )
    print(f"Replotted {len(paths)} figures for ${sample}")
    """
}
