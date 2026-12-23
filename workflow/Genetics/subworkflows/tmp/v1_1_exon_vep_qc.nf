#!/usr/bin/env nextflow
// Validate primary VEP coverage and sample distributed REF alleles independently.
nextflow.enable.dsl=2

process check_annotation {
    tag "$sg"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '16 GB'
    maxForks 3
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/qc", mode: 'copy', overwrite: false, pattern: '*.vep.audit.tsv'
    input:
    tuple val(sg), path(vcf), path(vep), path(verified), path(pvar)
    path fasta
    path fai
    path gzi
    output:
    path "${sg}.vep.audit.tsv"
    script:
    """
    set -euo pipefail
    python - <<'PY'
    import csv, gzip, subprocess
    from pathlib import Path
    with open('${verified}') as h:
        expected = int(next(csv.DictReader(h, delimiter=chr(9)))['variants'])
    source = {}
    with open('${pvar}') as handle:
        for line in handle:
            if line.startswith('#'): continue
            chrom, pos, varid, ref, alt = line.rstrip().split(chr(9))
            assert varid not in source
            source[varid] = (ref,alt)
    assert len(source) == expected
    ids = set()
    checked = 0
    with gzip.open('${vcf}', 'rt') as handle:
        for line in handle:
            if line.startswith('#'): continue
            chrom, pos, varid, ref, alt = line.rstrip().split(chr(9))[:5]
            assert varid not in ids, ('duplicate VCF ID',varid)
            arm, arm_pos = varid.split('-',1)
            assert (chrom,pos) == (arm,arm_pos) and source.get(varid) == (ref,alt), ('VCF/source mismatch',varid)
            ids.add(varid)
            if len(ids) <= 20 or len(ids) % 50000 == 0:
                seq = subprocess.check_output(['${params.user_dir}/miniconda3/envs/stats/bin/samtools','faidx','${fasta}',f'{chrom}:{pos}-{pos}'], text=True).splitlines()
                assert len(seq) == 2 and seq[1].upper() == ref.upper(), (varid,ref,seq)
                checked += 1
    assert len(ids) == expected and checked > 20, (len(ids),expected,checked)
    vep_ids, genes = set(), set()
    rows = codons = n_codons = 0
    with open('${vep}') as handle:
        for line in handle:
            if line.startswith('#'): continue
            fields = line.rstrip().split(chr(9))
            assert len(fields) >= 12
            varid, gene, codon = fields[0], fields[3], fields[11]
            vep_ids.add(varid)
            if gene not in ('','-','.'): genes.add(gene)
            if codon not in ('','-','.'):
                codons += 1
                n_codons += 'N' in codon.upper()
            rows += 1
    assert ids == vep_ids, ('VCF/VEP ID coverage',len(ids),len(vep_ids),len(ids-vep_ids),len(vep_ids-ids))
    with open('${sg}.vep.audit.tsv', 'x') as h:
        writer = csv.writer(h,delimiter=chr(9),lineterminator=chr(10))
        writer.writerow(['subgenome','sites','vep_rows','genes','codon_rows','codons_with_N','reference_checks'])
        writer.writerow(['${sg}',len(ids),rows,len(genes),codons,n_codons,checked])
    PY
    """
}

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    def base = "${params.output_dir}/${params.job}/process/${params.mod}"
    def fasta = "${params.home_dir}/00data/03ref/03ABD/abd_iwgscV1.fa.gz"
    def jobs = ['A','B','D'].collect { sg ->
        tuple(sg, file("${base}/annotate/${sg}.sites.vcf.gz",checkIfExists:true), file("${base}/variant/${sg}.vep.tsv",checkIfExists:true), file("${base}/logs/${sg}.verified.tsv",checkIfExists:true), file("${base}/${sg}_test.plink2.pvar",checkIfExists:true))
    }
    check_annotation(channel.fromList(jobs), file(fasta,checkIfExists:true), file("${fasta}.fai",checkIfExists:true), file("${fasta}.gzi",checkIfExists:true))
}
