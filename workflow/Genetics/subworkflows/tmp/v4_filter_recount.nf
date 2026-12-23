#!/usr/bin/env nextflow
/*
 * Recount v4_filtered sites and republish its counts + step summary.
 *
 * Why this exists: the first v4_filtered run counted pvar rows as ``wc -l - 1``,
 * which overcounts every chromosome by 11 because a PLINK2 pvar carries 12
 * header lines (11 ``##`` plus ``#CHROM``). The pfiles are correct; only the
 * published counts and summary were off by 11 sites per chromosome (253 total).
 * This entry recomputes the counts from the published pfiles without rerunning
 * plink2, and rewrites process/{mod}/variant/*.counts.tsv plus
 * stats/{mod}/{info,plots,logs}.
 *
 * n_sites_before comes from the source release counts (``n_het`` of the arms that
 * make up each linear chromosome) - the authoritative site count of the previous
 * step; n_sites_pass is recounted from the published v4 pvar.
 *
 * Launch from a vmap4 run folder:
 *   nextflow run .../subworkflows/tmp/v4_filter_recount.nf -c .../nextflow.config \
 *     --output_dir /data1/.../vmap4.VCF.V1 --job test_plink --mod v4_filtered
 */

nextflow.enable.dsl=2

include { v4_recount_chr; release_v4_filter_stats } from '../../modules/local/genotype/stats/stats_variant.nf'

params.job = 'test_plink'
params.mod = 'v4_filtered'
params.v4_dir = null
params.source_counts_dir = null
params.source_refchr_dir = null
// Named v4_* so the global --max_missing (0.05, the f3 site filter) cannot leak in.
params.v4_max_missing = 0.5

// Linear chromosome name -> the arm-numbered source files it was built from.
def refchrArms() {
    def pairs = [:]
    (1..7).each { n ->
        def base = (n - 1) * 6
        ['A', 'B', 'D'].eachWithIndex { arm, idx ->
            pairs["chr${n}${arm}".toString()] = [
                String.format('chr%03d', base + idx * 2 + 1),
                String.format('chr%03d', base + idx * 2 + 2),
            ]
        }
    }
    pairs['chrUn'] = ['chr000']
    pairs['Mit'] = ['chr043']
    return pairs
}

def refchrSubGenome(id) {
    def name = id.toString()
    if (name in ['chrUn', 'Mit', 'Chl']) {
        return 'Others'
    }
    return name[-1]
}

workflow {
    if (!params.output_dir || !params.job || !params.mod) {
        error 'v4_filter_recount: --output_dir, --job and --mod are required'
    }
    def v4_dir = params.v4_dir ?:
        "${params.output_dir}/${params.job}/process/${params.mod}"
    def source_counts = params.source_counts_dir ?:
        "${params.output_dir}/${params.job}/process/v3_filtered/variant"
    def source_refchr = params.source_refchr_dir ?:
        "${params.output_dir}/${params.job}/process/v3_refchr"
    def sample_dir = "${v4_dir}/sample"

    def pending = []
    refchrArms().each { id, arms ->
        def src_psam = file("${source_refchr}/${id}.plink2.psam")
        if (!src_psam.exists()) {
            return
        }
        def v4_pvar = file("${v4_dir}/${id}.plink2.pvar")
        def v4_psam = file("${v4_dir}/${id}.plink2.psam")
        def has_v4 = v4_pvar.exists() && v4_psam.exists()
        pending << tuple(
            id,
            refchrSubGenome(id),
            arms.join(','),
            has_v4.toString(),
            has_v4 ? v4_pvar : file("${source_refchr}/${id}.plink2.pvar"),
            has_v4 ? v4_psam : src_psam,
            src_psam,
        )
    }
    log.info "${params.c_green}v4_filter_recount: ${pending.size()} chromosomes under ${v4_dir}${params.c_reset}"

    def recounted = v4_recount_chr(
        channel.fromList(pending),
        channel.value(source_counts.toString()),
        channel.value(params.v4_max_missing.toString()),
        channel.value(sample_dir.toString()),
    )
    def removed = channel.fromPath("${sample_dir}/*.v4_ploidy_absent.info.tsv").collect()
    release_v4_filter_stats(recounted.counts.collect(), removed)
}
