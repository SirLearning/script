#!/usr/bin/env nextflow
// Merge verified exon arms and recode them to linear reference chromosomes.
nextflow.enable.dsl=2

process merge_refchr {
    tag "$sg"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 8
    memory '64 GB'
    maxForks 3
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}", mode: 'copy', overwrite: false, pattern: '*_test.plink2.{pgen,pvar,psam}'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', overwrite: false, pattern: '*.{log,verified.tsv}'

    input:
    tuple val(sg), val(prefixes), path(pgens), path(pvars), path(psams)

    output:
    tuple val(sg), path("${sg}_test.plink2.{pgen,pvar,psam}"), emit: pfile
    path "${sg}.verified.tsv", emit: verified

    script:
    def first = prefixes[0]
    def merge = prefixes.size() > 1 ? """printf '%s\\n' ${prefixes[1..-1].join(' ')} > merge.list
    plink2 --pfile ${first} --pmerge-list merge.list --allow-extra-chr --make-pgen --threads ${task.cpus} --memory 57344 --out merged""" : """plink2 --pfile ${first} --allow-extra-chr --make-pgen --threads ${task.cpus} --memory 57344 --out merged"""
    """
    set -euo pipefail
    ${merge}
    python - <<'PY'
    import sys
    sys.path.insert(0, '${params.src_dir}/python')
    from genetics.genomics.variant.ld_along_chr import write_pvar_refchr_update_maps
    write_pvar_refchr_update_maps(['merged.pvar'], 'update.chr', 'update.map')
    PY
    plink2 --pfile merged --allow-extra-chr --update-chr update.chr --update-map update.map \\
        --sort-vars --make-pgen pvar-cols=xheader --threads ${task.cpus} --memory 57344 --out ${sg}_test.plink2
    python - <<'PY'
    import sys
    import pandas as pd
    sys.path.insert(0, '${params.src_dir}/python')
    from infra.wheat.ref_v1 import get_ref_v1_chr_name, plink_segment_to_ref_position
    inputs = '${prefixes.join(' ')}'.split()
    expected_samples = pd.read_table(inputs[0] + '.psam')
    for prefix in inputs[1:]:
        assert expected_samples.equals(pd.read_table(prefix + '.psam')), (prefix, 'sample mismatch')
    assert expected_samples.equals(pd.read_table('${sg}_test.plink2.psam')), 'output sample mismatch'
    n = 0
    with open('expected.unsorted', 'x') as out:
        for prefix in inputs:
            with open(prefix + '.pvar') as handle:
                for line in handle:
                    if line.startswith('#'):
                        continue
                    chrom, pos, varid, ref, alt = line.rstrip().split(chr(9))
                    _, refpos = plink_segment_to_ref_position(int(chrom), int(pos))
                    print(get_ref_v1_chr_name(int(chrom)), refpos, varid, ref, alt, sep=chr(9), file=out)
                    n += 1
    with open('actual.unsorted', 'x') as out, open('${sg}_test.plink2.pvar') as handle:
        for line in handle:
            if not line.startswith('#'):
                out.write(line)
    with open('${sg}.verified.tsv', 'x') as out:
        print('subgenome', 'samples', 'variants', sep=chr(9), file=out)
        print('${sg}', len(expected_samples), n, sep=chr(9), file=out)
    PY
    export LC_ALL=C
    sort -T . expected.unsorted > expected.sorted
    sort -T . actual.unsorted > actual.sorted
    cmp expected.sorted actual.sorted
    """
}

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    def base = "${params.output_dir}/${params.job}/process/${params.mod}"
    def jobs = ['A', 'B', 'D', 'Others'].collect { sg ->
        def nums = sg == 'Others' ? [0] : (1..42).findAll { n -> ['A','A','B','B','D','D'][(n-1)%6] == sg }
        def ids = nums.collect { n -> String.format('chr%03d', n) }
        ids.each { id -> file("${base}/logs/${id}.exon.counts.tsv", checkIfExists:true) }
        def prefixes = ids.collect { id -> "${id}.exon.plink2" }
        tuple(sg, prefixes, prefixes.collect { file("${base}/arms/${it}.pgen", checkIfExists:true) }, prefixes.collect { file("${base}/arms/${it}.pvar", checkIfExists:true) }, prefixes.collect { file("${base}/arms/${it}.psam", checkIfExists:true) })
    }
    merge_refchr(Channel.fromList(jobs))
}
