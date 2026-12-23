#!/usr/bin/env nextflow
/*
 * Replot MAPQ-depth panel figures from the frozen 1 Mb tables in
 * params.mapq_1mb_dir (no BAM rescan). --mapq_check_dir overrides that directory.
 * Coverage and aneuploidy labels still come from the stats module.
 *
 * Restored from Cursor local history (2026-07-02). The original workflow used an
 * inner join against flagged_samples.tsv, which silently drops samples that were
 * never aneuploid-flagged; this version uses remainder joins so every requested
 * sample gets a figure set (abnormal_chr_list may be empty).
 *
 * Launch from a vmap4 run folder:
 *   mkdir -p /data/home/tusr1/01projects/vmap4/11aneuploidy/07run_mapq_check_replot/run_logs
 *   cd /data/home/tusr1/01projects/vmap4/11aneuploidy/07run_mapq_check_replot
 *   nextflow run .../subworkflows/tmp/mosdepth_aneuploidy_mapq_check_replot.nf \
 *     -c .../nextflow.config -c .../conf/mosdepth_aneuploidy_mapq_check_replot.config \
 *     --home_dir /data/home/tusr1/01projects/vmap4 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job benchmark \
 *     --mod aneuploidy_check
 */

nextflow.enable.dsl=2

include { mapq_check_replot_sample } from '../../modules/local/germplasm/bam_mapq_depth_bin.nf'

params.job = 'benchmark'
params.mod = 'aneuploidy_check'
// Optional: read the mapq tables / index from another stats module and only publish
// under ``mod``. Used when a screen in one module needs figures for its own samples
// (e.g. popdep_bench reusing aneuploidy_check scans instead of rescanning BAMs).
params.input_mod = null
params.mapq_check_dir = null
// Optional: read the label tables (coverage, abnormal chromosomes) from another stats
// base instead of stats/<input_mod|mod>. Used when the tables come from one job tree and
// the labels from a different one (e.g. test_plink tables + benchmark aneuploidy labels).
params.mapq_label_base = null
params.mapq_replot_samples_file = null

def stripMapqCheckSampleId(String sampleId) {
    def stripPattern = /(?:\.mosdepth\.summary\.txt|\.rmdup\.bam|_deduped\.bam|\.bam|_deduped|\.rmdup)+$/
    return sampleId.replaceAll(stripPattern, '')
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'mosdepth_aneuploidy_mapq_check_replot: --output_dir, --job, and --mod are required'
    }

    def input_base = params.mapq_label_base ?: "${params.output_dir}/${params.job}/stats/${params.input_mod ?: params.mod}"
    def mapq_info_dir = params.mapq_check_dir ?: params.mapq_1mb_dir
    def index_file = file("${input_base}/info/mapq_check/taxa_bam_index.tsv")
    def flagged_file = file("${input_base}/info/flagged_samples.tsv")

    // The index and flagged tables only supply the coverage label and the chromosome
    // annotation. They live in the module that scanned the BAMs, so a replot that reads
    // tables from another module (--input_mod) may not find them; the figures are still
    // valid without either, so a missing file only drops the annotation.
    def has_index = index_file.exists()
    def has_flagged = flagged_file.exists()
    if (!has_index) {
        log.info "mapq_check replot: no taxa_bam_index.tsv under ${input_base}/info/mapq_check, coverage labels omitted"
    }
    if (!has_flagged) {
        log.info "mapq_check replot: no flagged_samples.tsv under ${input_base}/info, chromosome annotations omitted"
    }

    tsv_in = Channel
        .fromPath("${mapq_info_dir}/*.mapq_depth_bin.tsv")
        .map { tsv ->
            def sample = stripMapqCheckSampleId(tsv.baseName.replace('.mapq_depth_bin', ''))
            tuple(sample, tsv)
        }

    if (params.mapq_replot_samples_file) {
        def allow = new HashSet(
            file(params.mapq_replot_samples_file).readLines().collect { it.trim() }.findAll { it }
        )
        log.info "mapq_check replot: restrict to ${allow.size()} sample(s) from ${params.mapq_replot_samples_file}"
        tsv_in = tsv_in.filter { sample, _tsv -> allow.contains(sample) }
    }

    // Both tables are read into plain maps rather than joined as channels: they are small,
    // and a channel join here produces a tuple shape that depends on the number of optional
    // tables, which breaks the downstream map closure.
    def coverage_map = [:]
    if (has_index) {
        index_file.readLines().drop(1).each { line ->
            def fields = line.split('\t')
            if (fields.size() >= 3) {
                coverage_map[stripMapqCheckSampleId(fields[0])] = fields[2]
            }
        }
    }
    def abnormal_map = [:]
    if (has_flagged) {
        def header = flagged_file.readLines().first().split('\t').toList()
        def i_sample = header.indexOf('sample')
        def i_abnormal = header.indexOf('abnormal_chr_list')
        if (i_sample >= 0 && i_abnormal >= 0) {
            flagged_file.readLines().drop(1).each { line ->
                def fields = line.split('\t', -1)
                if (fields.size() > i_abnormal) {
                    abnormal_map[stripMapqCheckSampleId(fields[i_sample])] = fields[i_abnormal]
                }
            }
        }
    }

    replot_in = tsv_in.map { sample, tsv ->
        tuple(
            sample,
            tsv,
            coverage_map.get(sample, '') ?: '',
            abnormal_map.get(sample, '') ?: '',
        )
    }

    mapq_check_replot_sample(replot_in)
}
