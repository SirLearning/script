nextflow.enable.dsl=2

process collect_mapq_qc_gate {
    tag "mapq_qc_gate"

    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info/mapq_check", mode: 'copy', pattern: "*.mapq_qc_gate.tsv"

    input:
    path qc_files

    output:
    path("${params.mod}.mapq_qc_gate.tsv")

    script:
    def files = (qc_files instanceof List) ? qc_files : [qc_files]
    def args = files.collect { "'" + it.toString() + "'" }.join(", ")
    """
    #!/usr/bin/env python
    from genetics.germplasm.sample.bam_mapq_qc_gate import collect_sample_qc_tsvs

    collect_sample_qc_tsvs([${args}], "${params.mod}.mapq_qc_gate.tsv")
    """
}
