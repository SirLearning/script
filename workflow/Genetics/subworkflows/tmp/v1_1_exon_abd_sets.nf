#!/usr/bin/env nextflow
// Primary A/B/D masks; the original unplaced annotation is deliberately excluded.
nextflow.enable.dsl=2

include { coding_mask_from_vep; dual_af_from_afreq; variant_sets_build } from '../../modules/local/genotype/stats/stats_cohort.nf'

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    def base = "${params.output_dir}/${params.job}/process/${params.mod}/variant"
    def no_site = file("${projectDir}/../../assets/NO_SITE_ANNO",checkIfExists:true)
    def no_expr = file("${projectDir}/../../assets/NO_GENE_EXPR",checkIfExists:true)
    def jobs = ['A','B','D'].collect { sg ->
        tuple(sg, file("${base}/${sg}.vep.tsv",checkIfExists:true), file("${base}/${sg}.wgs_core.afreq",checkIfExists:true), file("${base}/${sg}.assoc.afreq",checkIfExists:true))
    }
    def ch_jobs = channel.fromList(jobs)
    def mask = coding_mask_from_vep(ch_jobs.map { id, vep, wgs, wap -> tuple(id, vep) }).table
    def af = dual_af_from_afreq(ch_jobs.map { id, vep, wgs, wap -> tuple(id, wgs, wap) }).table
    variant_sets_build(mask.join(af).map { id, coding, freq -> tuple(id, coding, freq, no_site, no_expr) })
}
