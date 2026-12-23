#!/usr/bin/env nextflow
/*
 * Replot the sample-structure figures of one mod from existing artefacts,
 * adding the ploidy-coloured (*.ploidy.png) variants. No IBS distance, LD
 * pruning or PCA is recomputed:
 *   - ref IBS      process/{mod}/sample/{A,B,D,Others}.info.{scount,smiss}
 *   - IBS MDS      process/{mod}/ibs/{A,B,D,Others}.ibs.mibs{,.id}
 *   - LD-pruned PCA process/{mod}/pca_ld/{A,B,D}.pca.ld.eigenvec|eigenval
 *
 * Ploidy plots are on for test_common_inter / test_common_only (or wherever
 * --sample_ploidy_plots true is set); the Group-coloured figures are rewritten
 * with identical content.
 *
 * Example:
 *   cd /data/home/tusr1/01projects/vmap4/16stats.genome/91run_sample_ploidy_replot
 *   nextflow run .../subworkflows/tmp/sample_ploidy_replot.nf -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 --job test_plink --mod test_common_only
 */

nextflow.enable.dsl=2

include {
    sample_ref_ibs_stats
    sample_ibs_mds_plot
    sample_plink1_pca_ld_plot
} from '../../modules/local/genotype/stats/stats_sample.nf'

params.job = 'test_plink'
params.mod = null
params.process_dir = null

workflow {
    if (!params.mod) {
        error 'sample_ploidy_replot: --mod is required (test_common_inter, test_common_only)'
    }
    if (!(params.mod in ['test_common_inter', 'test_common_only'])) {
        error "sample_ploidy_replot: unsupported mod ${params.mod}"
    }
    if (!params.output_dir || !params.job) {
        error 'sample_ploidy_replot: --output_dir and --job are required'
    }

    def proc = params.process_dir ?: "${params.output_dir}/${params.job}/process/${params.mod}"
    def group_file = file("${params.output_dir}/meta_data/sample_group.txt")
    def idxstats = file("${params.output_dir}/meta_data/vmap4_v1_idxstat_summary.txt")
    def subgenomes = ['A', 'B', 'D', 'Others']

    // Reference IBS: reuse the per-subgenome --het/missing counts from assess.
    def ch_scount = channel.from(subgenomes.collect { sg ->
        tuple(sg, "sub${sg}", file("${proc}/sample/${sg}.info.scount", checkIfExists: true))
    })
    def ch_smiss = channel.from(subgenomes.collect { sg ->
        tuple(sg, "sub${sg}", file("${proc}/sample/${sg}.info.smiss", checkIfExists: true))
    })
    sample_ref_ibs_stats(group_file, idxstats, ch_scount, ch_smiss)

    // IBS MDS: only the square similarity matrix is read.
    def ch_ibs = channel.from(subgenomes.collect { sg ->
        def mibs = file("${proc}/ibs/${sg}.ibs.mibs", checkIfExists: true)
        def ids = file("${proc}/ibs/${sg}.ibs.mibs.id", checkIfExists: true)
        tuple(sg, "sub${sg}", mibs, ids)
    })
    sample_ibs_mds_plot(group_file, ch_ibs)

    // LD-pruned PCA: Others has no pruned eigenvec.
    def ch_pca_ld = channel.from(['A', 'B', 'D'].collect { sg ->
        def eigenvec = file("${proc}/pca_ld/${sg}.pca.ld.eigenvec", checkIfExists: true)
        def eigenval = file("${proc}/pca_ld/${sg}.pca.ld.eigenval", checkIfExists: true)
        tuple(sg, "sub${sg}", eigenvec, eigenval)
    })
    sample_plink1_pca_ld_plot(group_file, ch_pca_ld)
}
