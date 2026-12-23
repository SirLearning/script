#!/usr/bin/env nextflow
// Full pre-MAC panel. No missingness, polymorphism or heterozygosity gate.
nextflow.enable.dsl=2

process check_mac_samples {
    tag "$sg"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '2 GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/v1_check_mac/sample", mode: 'copy', overwrite: false

    input:
    tuple val(sg), path(original, stageAs: 'original.keep'), path(meta)

    output:
    tuple val(sg), path("${sg}.keep")
    path("${sg}.excluded.tsv")

    script:
    """
    python - <<'PY'
    import csv
    panel = '$sg'
    dropped_d = set('ABD_0042 ABD_0298 ABD_0315 ABD_0317 JZ174 P1499A P1508A P1567A P1568A P1581A P1613A P1828A P2029A'.split())
    dropped_aa = set('AB_0043 AB_0092 AB_0144 AB_0205 WE092A'.split())
    ids = open('original.keep').read().splitlines()[1:]
    rows = [r for r in csv.DictReader(open('$meta'), delimiter=chr(9)) if r['keep']=='True']
    assert len(set(ids)) == len(ids) == len(rows)
    assert set(ids) == {r['merged_taxon'] for r in rows}
    assert all(float(r['depth']) >= 1 and r['ploidy_class'] in {'hexaploid','tetraploid','strangulata'} for r in rows)
    assert not any(i.startswith(('A_', 'S_')) or i == 'CS_mp_2018_8X' for i in ids)
    drop = (dropped_d if panel == 'D' else dropped_aa)
    assert drop <= set(ids)
    kept = [i for i in ids if i not in drop]
    assert len(kept) == dict(A=5470, B=5470, D=5270, Others=5704)[panel]
    with open(panel+'.keep','x') as out:
        print('#IID', *kept, sep=chr(10), file=out)
    with open(panel+'.excluded.tsv','x') as out:
        print('IID','corrected_ploidy',sep=chr(9),file=out)
        for i in sorted(drop):
            print(i,'AABB' if panel=='D' else 'AA',sep=chr(9),file=out)
    PY
    """
}

process check_mac_extract {
    tag "$id"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '28 GB'
    maxForks 10
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/v1_check_mac", mode: 'copy', overwrite: false, pattern: '*.plink2.{pgen,pvar,psam}'
    publishDir "${params.output_dir}/${params.job}/process/v1_check_mac/logs", mode: 'copy', overwrite: false, pattern: '*.log'
    publishDir "${params.output_dir}/${params.job}/process/v1_check_mac/variant", mode: 'copy', overwrite: false, pattern: '*.counts.tsv'

    input:
    tuple val(sg), val(id), path(pgen,stageAs:'src/*'), path(pvar,stageAs:'src/*'), path(psam,stageAs:'src/*'), path(bim), path(bed), path(keep)

    output:
    path("${id}.plink2.{pgen,pvar,psam}"), optional: true
    path("${id}.plink2.log"), optional: true
    path("${id}.counts.tsv"), emit: counts

    script:
    """
    set -euo pipefail
    if [[ '$id' != chr044 ]]; then
        plink2 --pfile src/${id}.plink2 --keep $keep --extract bed0 $bed \
            --snps-only just-acgt --make-pgen pvar-cols=xheader \
            --threads $task.cpus --memory 24576 --out ${id}.plink2
    fi
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    python - <<'PY'
    import numpy as np
    import pandas as pd
    import pyarrow as pa
    import pyarrow.csv as csv
    from pathlib import Path
    name = '$id'
    prefix = name + '.plink2'
    ids = set(open('$keep').read().splitlines()[1:])
    bed = pd.read_table('$bed', header=None)
    start, end = bed[1].values, bed[2].values
    assert (bed[0] == int(name[3:])).all() and (start < end).all() and (start[1:] >= end[:-1]).all()
    if name != 'chr044':
        selected = pd.read_table(prefix+'.psam')['#IID']
        assert len(selected) == len(ids) and set(selected) == ids
        assert Path(prefix+'.pgen').stat().st_size > 12
        with open(prefix+'.pvar') as handle:
            header = next(line for line in handle if not line.startswith('##'))
            assert header.split() == ['#CHROM','POS','ID','REF','ALT']
    else:
        assert ids <= set(pd.read_table('src/'+prefix+'.psam')['#IID'])
    # The original BIM is an independent, compact list of sites. Match every
    # selected position and allele pair in order against the output PVAR.
    def batches(filename, names, skip):
        return csv.open_csv(filename,
            read_options=csv.ReadOptions(column_names=names, skip_rows=skip, block_size=8388608, use_threads=False),
            parse_options=csv.ParseOptions(delimiter=chr(9)),
            convert_options=csv.ConvertOptions(column_types={k:pa.int64() if k=='pos' else pa.string() for k in names}))
    n = inside = kept = 0
    if name != 'chr044':
        with open(prefix+'.pvar') as fh:
            skip = next(i+1 for i,line in enumerate(fh) if line.startswith('#CHROM'))
        output = iter(batches(prefix+'.pvar',['chrom','pos','id','ref','alt'],skip))
        chunk = None
    for batch in batches('$bim',['chrom','id','cm','pos','alt','ref'],0):
        n += len(batch)
        pos = batch.column('pos').to_numpy() - 1
        k = start.searchsorted(pos, side='right')-1
        ok = (k>=0) & (pos<end[k])
        inside += int(ok.sum())
        import pyarrow.compute as pc
        acgt = pa.array(list('ACGT'))
        for key in ('ref','alt'):
            ok &= pc.is_in(batch.column(key), value_set=acgt).to_numpy(zero_copy_only=False)
        expected = batch.filter(pa.array(ok))
        kept += len(expected)
        assert name != 'chr044' or not len(expected)
        offset = 0
        while offset < len(expected):
            if chunk is None or not len(chunk):
                chunk = next(output)
            size = min(len(chunk), len(expected)-offset)
            for key in ('chrom','pos','id','ref','alt'):
                assert expected.column(key).slice(offset,size).equals(chunk.column(key).slice(0,size)), (name,key,kept)
            offset += size
            chunk = chunk.slice(size)
    if name != 'chr044':
        assert kept > 0 and not len(chunk) and next(output,None) is None
    with open(name+'.counts.tsv','x') as out:
        print('chrom','sub_genome','n_samples','n_input','n_keep80','n_snp_keep80',sep=chr(9),file=out)
        print(name,'$sg',len(ids),n,inside,kept,sep=chr(9),file=out)
    PY
    """
}

workflow {
    if (params.mod != 'v1_check_mac' || params.job != 'test_plink') error 'Expected test_plink/v1_check_mac'
    def base = "${params.output_dir}/${params.job}/process"
    def panels = Channel.fromList(['A','B','D','Others']).map { sg ->
        tuple(sg, file("${base}/v1_filtered/sample/${sg}.keep",checkIfExists:true),
                  file("${base}/v1_filtered/sample/${sg}.sample_filter.tsv",checkIfExists:true))
    }
    check_mac_samples(panels)
    def arms = Channel.fromList([43,44,0] + (1..42).toList()).map { n ->
        def sg = (n==0 || n>42) ? 'Others' : ['A','A','B','B','D','D'][(n-1)%6]
        def id = String.format('chr%03d', n)
        def src = "${base}/main_v1/${id}"
        tuple(sg, id, file("${src}.plink2.pgen",checkIfExists:true),file("${src}.plink2.pvar",checkIfExists:true),
              file("${src}.plink2.psam",checkIfExists:true),file("${src}.plink.bim",checkIfExists:true),
              file("${base}/v1_popdep/keep80/${id}.popdep.cv_reliable.keep80.bed.gz",checkIfExists:true))
    }
    check_mac_extract(arms.combine(check_mac_samples.out[0], by:0))
}
