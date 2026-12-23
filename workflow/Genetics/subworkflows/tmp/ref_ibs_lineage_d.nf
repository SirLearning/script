#!/usr/bin/env nextflow
/*
 * Reference-IBS plots per subgenome, with DD samples coloured by coarse
 * dd_lineage for the D subgenome. Reuses the published sample scount/smiss
 * artefacts; no genotype or IBS recomputation.
 *
 * Adds next to the existing set:
 *   D.sample.ref_ibs.reg_vs_miss.lineage.png
 *   <A,B,D,Others>.sample.ref_ibs.reg_vs_map.png (+ .ploidy)
 * AABBDD keeps its genome-formula colour (#CCBB44); the 600 DD samples are
 * split into L1 / L1/L2 / L2 / L3 / new_download. Only D carries DD samples,
 * so the lineage variant is skipped for the other subgenomes.
 *
 * Example:
 *   cd /data/home/tusr1/01projects/vmap4/18stats.genome/05run_ref_ibs_lineage_d
 *   nextflow run .../subworkflows/tmp/ref_ibs_lineage_d.nf -c .../nextflow.config \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 --job test_plink --mod test_common_inter \
 *     --sample_lineage_file /data/home/tusr1/git/DBone/src/main/resources/curation_dict/curation_d_token_taxonomy.tsv
 */

nextflow.enable.dsl=2

include { sample_ref_ibs_stats } from '../../modules/local/genotype/stats/stats_sample.nf'

params.job = 'test_plink'
params.mod = null
params.process_dir = null
params.sample_ploidy_plots = true
params.sample_lineage_file = null

workflow {
    if (!params.mod) {
        error 'ref_ibs_lineage_d: --mod is required'
    }
    if (!params.output_dir || !params.job) {
        error 'ref_ibs_lineage_d: --output_dir and --job are required'
    }
    if (!params.sample_lineage_file) {
        error 'ref_ibs_lineage_d: --sample_lineage_file is required'
    }

    def proc = params.process_dir ?: "${params.output_dir}/${params.job}/process/${params.mod}"
    def group_file = file("${params.output_dir}/meta_data/sample_group.txt")
    def idxstats = file("${params.output_dir}/meta_data/vmap4_v1_idxstat_summary.txt")

    // Only the D subgenome carries DD samples, i.e. only D can be lineage-coloured.
    def subgenomes = ['A', 'B', 'D', 'Others']
    def ch_scount = channel.from(subgenomes.collect { sg ->
        tuple(sg, "sub${sg}", file("${proc}/sample/${sg}.info.scount", checkIfExists: true))
    })
    def ch_smiss = channel.from(subgenomes.collect { sg ->
        tuple(sg, "sub${sg}", file("${proc}/sample/${sg}.info.smiss", checkIfExists: true))
    })

    sample_ref_ibs_stats(group_file, idxstats, ch_scount, ch_smiss)
}
