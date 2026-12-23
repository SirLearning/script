#!/usr/bin/env nextflow
// One verified packed WAP genotype matrix per subgenome for reuse across traits.
nextflow.enable.dsl=2

process prepare_bed {
    tag "$sg"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 8
    memory '32 GB'
    maxForks 2
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/analysis_input", mode: 'copy', overwrite: false, pattern: '*.analysis.{bed,bim,fam}'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/analysis_input", mode: 'copy', overwrite: false, pattern: '*.{bed.audit.tsv,concordance.log}'
    input:
    tuple val(sg), val(prefix), path(pgen), path(pvar), path(psam)
    path keep
    output:
    tuple val(sg), path("${sg}.analysis.{bed,bim,fam}"), emit: bfile
    path "${sg}.bed.audit.tsv"
    path "${sg}.concordance.log"
    script:
    """
    set -euo pipefail
    plink2 --pfile ${prefix} --keep ${keep} --allow-extra-chr --make-bed \\
        --threads ${task.cpus} --memory 28000 --out ${sg}.analysis
    plink2 --bfile ${sg}.analysis --pgen-diff ${prefix} include-missing --allow-extra-chr \\
        --threads ${task.cpus} --memory 28000 --out ${sg}.concordance
    python - <<'PY'
    import csv, itertools, re
    with open('${keep}') as h:
        keep = [line.strip() for line in h if line.strip() and not line.startswith('#')]
    with open('${sg}.analysis.fam') as h:
        samples = [line.split()[1] for line in h]
    assert len(samples) == len(set(samples)) and set(samples) == set(keep)
    count = same_alt = 0
    with open('${pvar}') as source, open('${sg}.analysis.bim') as target:
        variants = (line.rstrip().split(chr(9)) for line in source if not line.startswith('#'))
        bim = (line.split() for line in target)
        for a, b in itertools.zip_longest(variants, bim):
            assert a is not None and b is not None and len(a) == 5 and len(b) == 6
            assert (a[0], a[1], a[2]) == (b[0], b[3], b[1]), (a[:3], b[:4])
            assert {a[3], a[4]} == {b[4], b[5]} and a[3] != a[4]
            same_alt += b[4] == a[4]
            count += 1
    with open('${sg}.concordance.pdiff') as h:
        assert sum(1 for line in h) == 1
    log = open('${sg}.concordance.log').read()
    match = re.search(r'--pgen-diff: (\\d+) samples and (\\d+) variants compared, (\\d+) differences', log)
    assert match and tuple(map(int, match.groups())) == (len(samples), count, 0)
    with open('${sg}.bed.audit.tsv', 'x') as h:
        writer = csv.writer(h, delimiter=chr(9), lineterminator=chr(10))
        writer.writerow(['subgenome','samples','variants','A1_equals_ALT','hardcall_differences'])
        writer.writerow(['${sg}',len(samples),count,same_alt,0])
    PY
    """
}

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    def base = "${params.output_dir}/${params.job}/process/${params.mod}"
    def selected = params.analysis_subgenomes ? "${params.analysis_subgenomes}".split(',').collect { it.trim() } : ['A','B','D']
    if (!selected || selected.any { !(it in ['A','B','D','Others']) } || selected.toSet().size() != selected.size()) error 'Invalid analysis_subgenomes'
    def jobs = selected.collect { sg ->
        def prefix = "${sg}_test.plink2"
        tuple(sg, prefix, file("${base}/${prefix}.pgen",checkIfExists:true), file("${base}/${prefix}.pvar",checkIfExists:true), file("${base}/${prefix}.psam",checkIfExists:true))
    }
    prepare_bed(Channel.fromList(jobs), file("${base}/sample/assoc.common.keep",checkIfExists:true))
}
