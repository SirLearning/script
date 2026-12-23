#!/usr/bin/env nextflow
/*
 * Run the mapq_check figure set (the 13 panels under aneuploidy_check) for an explicit
 * list of BAMs, publishing into another job/mod tree.
 *
 * The two processes are the same ones the aneuploidy_check cohort run uses
 * (modules/local/germplasm/bam_mapq_depth_bin.nf): one scan per BAM writes
 * `<sample>.mapq_depth_bin.tsv` + `<sample>.mapq_qc.tsv`, then the replot process turns
 * each table into the 13 figures. Nothing is recomputed for samples already scanned —
 * pass the existing TSVs with publishDir copy semantics instead.
 *
 * With `--job benchmark --mod popdep_bench` the outputs land in
 *   {output_dir}/{job}/stats/{mod}/info/mapq_check/             tables + logs
 *   {output_dir}/{job}/stats/{mod}/plots/mapq_check/<sample>/   13 PNGs per sample
 *
 * Analysis does not read that stats tree. It reads params.mapq_1mb_dir
 * (test_plink/process/v1_mapq_1mb). Copy a replacement table into that
 * directory before the next analysis run.
 *
 * Launch from a vmap4 run folder and log the command in doc/progress/YYYY-MM-DD.md
 * (#### NF replay). Example:
 *   nextflow run .../subworkflows/tmp/mapq_check_selected.nf \
 *     -c .../nextflow.config -c .../conf/mosdepth_aneuploidy_mapq.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job benchmark --mod popdep_bench \
 *     --bams 'P0255=/path/P0255_deduped.bam' \
 *     --coverages 'P0255=0.42'
 */

nextflow.enable.dsl=2

include {
    bam_mapq_depth_bin_sample
    mapq_check_replot_sample
} from '../../modules/local/germplasm/bam_mapq_depth_bin.nf'

// Local copy of collect_mapq_qc_gate: the shared module assumes `genetics` is on
// PYTHONPATH (it is in the main pipeline), while tmp entries must insert src/python.
process collect_qc_gate_local {
    tag "mapq_qc_gate"

    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info/mapq_check", mode: 'copy', pattern: "*.mapq_qc_gate.tsv"

    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '2 GB'

    input:
    path qc_files

    output:
    path("${params.mod}.mapq_qc_gate.tsv")

    script:
    def files = (qc_files instanceof List) ? qc_files : [qc_files]
    def args = files.collect { "'" + it.toString() + "'" }.join(", ")
    """
    #!/usr/bin/env python
    import sys

    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.germplasm.sample.bam_mapq_qc_gate import collect_sample_qc_tsvs

    collect_sample_qc_tsvs([${args}], "${params.mod}.mapq_qc_gate.tsv")
    """
}

params.job = 'benchmark'
params.mod = 'popdep_bench'
params.bams = null
params.coverages = null
params.abnormal_chrs = null
params.mapq_bin_size_bp = 1000000
params.mapq_samtools = 'samtools'

process scan_mapq_check {
    tag "${sample}"

    def publish_base = "${params.output_dir}/${params.job}/stats/${params.mod}"
    publishDir "${publish_base}/info/mapq_check", mode: 'copy', pattern: "*.mapq_depth_bin.tsv"
    publishDir "${publish_base}/info/mapq_check", mode: 'copy', pattern: "*.mapq_depth.log"
    publishDir "${publish_base}/info/mapq_check", mode: 'copy', pattern: "*.mapq_qc.tsv"

    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '4 GB'
    errorStrategy 'terminate'

    input:
    // Explicit fixed names for both files: the QC gate runs `samtools view <bam> <region>`,
    // which resolves the index as `<bam>.bai` in the task directory. Nextflow does not
    // stage that companion automatically for a symlinked input, so it is declared here.
    tuple val(sample), path(bam, stageAs: 'input.bam'), path(bai, stageAs: 'input.bam.bai')

    output:
    tuple val(sample), path("${sample}.mapq_depth_bin.tsv"), emit: tsv
    path("${sample}.mapq_qc.tsv"), emit: qc
    path("${sample}.mapq_depth.log"), emit: log

    script:
    """
    #!/usr/bin/env python
    import sys

    sys.stdout = open("${sample}.mapq_depth.log", "w")
    sys.stderr = sys.stdout

    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.germplasm.sample.bam_mapq_depth_bin import run_sample_mapq_depth_bins

    print("MAPQ-depth bin scan: sample=${sample}, bam=${bam}")
    run_sample_mapq_depth_bins(
        sample="${sample}",
        bam_path="${bam}",
        output_tsv="${sample}.mapq_depth_bin.tsv",
        plot_dir=".",
        bin_size_bp=${params.mapq_bin_size_bp ?: 1000000},
        samtools="${params.mapq_samtools ?: 'samtools'}",
        threads=${task.cpus},
        make_plots=False,
    )

    from genetics.germplasm.sample.bam_mapq_qc_gate import run_sample_qc

    qc = run_sample_qc(
        sample="${sample}",
        mapq_tsv="${sample}.mapq_depth_bin.tsv",
        output_tsv="${sample}.mapq_qc.tsv",
        bam_path="${bam}",
        samtools="${params.mapq_samtools ?: 'samtools'}",
        threads=${task.cpus},
    )
    print(f"QC gate: flag={bool(qc['qc_flag'].iloc[0])} reason={qc['qc_reason'].iloc[0]}")
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'mapq_check_selected: --output_dir, --job and --mod are required'
    }
    if (!params.user_dir) {
        error 'mapq_check_selected: --user_dir is required (Conda stats env)'
    }
    if (!params.bams) {
        error 'mapq_check_selected: --bams is required, e.g. "S1=/path/a.bam,S2=/path/b.bam"'
    }

    def parse_pairs = { String spec, String flag ->
        def out = [:]
        if (!spec) return out
        spec.split(',').collect { it.trim() }.findAll { it }.each { item ->
            def parts = item.split('=')
            if (parts.size() != 2) {
                error "mapq_check_selected: ${flag} entries must be sample=value, got '${item}'"
            }
            out[parts[0].trim()] = parts[1].trim()
        }
        return out
    }

    def coverage_map = parse_pairs(params.coverages, '--coverages')
    def abnormal_map = parse_pairs(params.abnormal_chrs, '--abnormal_chrs')

    def entries = params.bams.split(',').collect { it.trim() }.findAll { it }.collect { item ->
        def parts = item.split('=')
        if (parts.size() != 2) {
            error "mapq_check_selected: --bams entries must be sample=path, got '${item}'"
        }
        tuple(parts[0].trim(), parts[1].trim())
    }

    Channel.fromList(entries)
        .map { sample, bam_path ->
            tuple(
                sample,
                file(bam_path, checkIfExists: true),
                file("${bam_path}.bai", checkIfExists: true),
            )
        }
        .set { ch_bam }

    scan_mapq_check(ch_bam)

    replot_in = scan_mapq_check.out.tsv
        .map { sample, tsv ->
            tuple(
                sample,
                tsv,
                coverage_map.containsKey(sample) ? coverage_map[sample] : '',
                abnormal_map.containsKey(sample) ? abnormal_map[sample] : '',
            )
        }

    mapq_check_replot_sample(replot_in)
    collect_qc_gate_local(scan_mapq_check.out.qc.collect())
}
