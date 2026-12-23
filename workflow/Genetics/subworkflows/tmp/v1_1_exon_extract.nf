#!/usr/bin/env nextflow
// Extract every annotated exon site from the existing v1_check_mac pfiles.
nextflow.enable.dsl=2

process extract_exon_arm {
    tag "$id"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '28 GB'
    maxForks 8
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/arms", mode: 'copy', overwrite: false, pattern: '*.plink2.{pgen,pvar,psam}'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', overwrite: false, pattern: '*.{log,counts.tsv}'

    input:
    tuple val(id), val(chrom), path(pgen), path(pvar), path(psam)
    path exon_bed

    output:
    tuple val(id), path("${id}.exon.plink2.{pgen,pvar,psam}"), emit: pfiles
    path "${id}.exon.counts.tsv", emit: counts

    script:
    """
    set -euo pipefail
    plink2 --pfile ${id}.plink2 --extract bed0 ${exon_bed} --allow-extra-chr \\
        --make-pgen pvar-cols=xheader --threads ${task.cpus} --memory 24576 --out ${id}.exon.plink2
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    python - <<'PY'
    import csv
    import numpy as np
    import pandas as pd
    import pyarrow as pa
    import pyarrow.csv as pacsv
    import pyarrow.compute as pc

    bed = pd.read_table('${exon_bed}', header=None, dtype={0: str})
    intervals = bed.loc[bed[0] == '${chrom}', [1, 2]].to_numpy(dtype=np.int64)
    assert len(intervals) and np.all(intervals[:, 0] < intervals[:, 1])
    assert np.all(intervals[1:, 0] >= intervals[:-1, 1])
    source_samples = pd.read_table('${id}.plink2.psam', comment=None)
    output_samples = pd.read_table('${id}.exon.plink2.psam', comment=None)
    assert source_samples.equals(output_samples), '${id}: sample records changed'
    names = ['chrom', 'pos', 'id', 'ref', 'alt']
    types = {name: (pa.int64() if name == 'pos' else pa.string()) for name in names}
    def batches(path):
        with open(path) as handle:
            skip = next(i + 1 for i, line in enumerate(handle) if line.startswith('#CHROM'))
        return pacsv.open_csv(path, read_options=pacsv.ReadOptions(column_names=names, skip_rows=skip, block_size=8388608, use_threads=False), parse_options=pacsv.ParseOptions(delimiter=chr(9)), convert_options=pacsv.ConvertOptions(column_types=types))
    output = iter(batches('${id}.exon.plink2.pvar'))
    chunk = None
    selected = total = 0
    starts, ends = intervals[:, 0], intervals[:, 1]
    for batch in batches('${id}.plink2.pvar'):
        total += len(batch)
        assert pc.all(pc.equal(batch.column('chrom'), '${chrom}')).as_py()
        positions = batch.column('pos').to_numpy() - 1
        index = starts.searchsorted(positions, side='right') - 1
        keep = (index >= 0) & (positions < ends[index])
        expected = batch.filter(pa.array(keep))
        selected += len(expected)
        offset = 0
        while offset < len(expected):
            if chunk is None or not len(chunk):
                chunk = next(output)
            size = min(len(chunk), len(expected) - offset)
            for key in names:
                assert expected.column(key).slice(offset, size).equals(chunk.column(key).slice(0, size)), ('${id}', key, selected)
            offset += size
            chunk = chunk.slice(size)
    assert selected > 0 and chunk is not None and not len(chunk) and next(output, None) is None
    with open('${id}.exon.counts.tsv', 'x') as handle:
        writer = csv.writer(handle, delimiter=chr(9), lineterminator=chr(10))
        writer.writerow(['arm', 'source_variants', 'exon_variants', 'samples'])
        writer.writerow(['${id}', total, selected, len(source_samples)])
    PY
    """
}

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    def base = "${params.output_dir}/${params.job}/process"
    def bed = file("${base}/test_wap_exon/annotate/test_wap_exon.extract.bed", checkIfExists: true)
    def source = "${base}/v1_check_mac"
    def arms = Channel.fromList((0..42).toList()).map { n ->
        def id = String.format('chr%03d', n)
        tuple(id, n.toString(), file("${source}/${id}.plink2.pgen", checkIfExists:true), file("${source}/${id}.plink2.pvar", checkIfExists:true), file("${source}/${id}.plink2.psam", checkIfExists:true))
    }
    extract_exon_arm(arms, bed)
}
