#!/usr/bin/env nextflow
// Re-annotate chrUn with a verified run-local alias of the numeric 0 FASTA.
nextflow.enable.dsl=2

process annotate_chrUn {
    conda "${params.user_dir}/miniconda3/envs/anno"
    cpus 16
    memory '64 GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/supplement/chrUn", mode: 'copy', overwrite: false, pattern: 'Others.corrected.vep.tsv'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/supplement/chrUn", mode: 'copy', overwrite: false, pattern: 'chrUn.reference.audit.tsv'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/supplement/chrUn", mode: 'copy', overwrite: false, pattern: 'Others.corrected.vep.log'
    input:
    path fasta
    path fasta_fai
    path fasta_gzi
    path vcf
    tuple path(gff), path(gff_tbi)
    output:
    path 'Others.corrected.vep.tsv'
    path 'chrUn.reference.audit.tsv'
    path 'Others.corrected.vep.log'
    script:
    """
    set -euo pipefail
    ${params.user_dir}/miniconda3/envs/stats/bin/samtools faidx ${fasta} 0 | awk 'NR==1 {print ">chrUn"; next} {print}' | bgzip -c > chrUn.fa.gz
    ${params.user_dir}/miniconda3/envs/stats/bin/samtools faidx chrUn.fa.gz
    ${params.user_dir}/miniconda3/envs/stats/bin/samtools faidx ${fasta} 0 | tail -n +2 | tr -d '\\n' | sha256sum | cut -d ' ' -f1 > original.hash
    ${params.user_dir}/miniconda3/envs/stats/bin/samtools faidx chrUn.fa.gz chrUn | tail -n +2 | tr -d '\\n' | sha256sum | cut -d ' ' -f1 > alias.hash
    cmp original.hash alias.hash
    python - <<'PY'
    import csv, gzip, subprocess
    with open('${fasta_fai}') as h:
        source = next(line.split(chr(9)) for line in h if line.split(chr(9))[0] == '0')
    with open('chrUn.fa.gz.fai') as h:
        alias = next(line.split(chr(9)) for line in h if line.split(chr(9))[0] == 'chrUn')
    assert int(source[1]) == int(alias[1]) == 480980714
    checked = seen = 0
    with gzip.open('${vcf}', 'rt') as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            seen += 1
            if seen > 50 and seen % 4000:
                continue
            chrom, pos, varid, ref, alt = line.split(chr(9))[:5]
            assert chrom == 'chrUn' and len(ref) == 1
            seq = subprocess.check_output(['${params.user_dir}/miniconda3/envs/stats/bin/samtools','faidx','chrUn.fa.gz',f'chrUn:{pos}-{pos}'], text=True).splitlines()[1].upper()
            assert seq == ref.upper(), (varid, ref, seq)
            checked += 1
    assert checked > 50
    with open('chrUn.reference.audit.tsv', 'x') as handle:
        writer = csv.writer(handle, delimiter=chr(9), lineterminator=chr(10))
        version = subprocess.check_output(['${params.user_dir}/miniconda3/envs/stats/bin/samtools','--version'], text=True).splitlines()[0]
        writer.writerow(['source_contig','alias_contig','length','sha256','ref_alleles_checked','samtools_version'])
        writer.writerow(['0','chrUn',source[1],open('alias.hash').read().strip(),checked,version])
    PY
    vep --input_file ${vcf} --output_file Others.corrected.vep.tsv --gff ${gff} \\
        --fasta chrUn.fa.gz --species ${params.vep_species} --tab --force_overwrite \\
        --buffer_size ${params.vep_buffer_size} --fork ${task.cpus} --fields ${params.vep_fields} \\
        > Others.corrected.vep.log 2>&1
    """
}

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    def base = "${params.output_dir}/${params.job}/process/${params.mod}/annotate"
    def fasta = "${params.home_dir}/00data/03ref/03ABD/abd_iwgscV1.fa.gz"
    annotate_chrUn(file(fasta, checkIfExists:true), file("${fasta}.fai", checkIfExists:true), file("${fasta}.gzi", checkIfExists:true), file("${base}/Others.sites.vcf.gz", checkIfExists:true), tuple(file("${base}/v1_1_exon.vep.gff3.gz", checkIfExists:true), file("${base}/v1_1_exon.vep.gff3.gz.tbi", checkIfExists:true)))
}
