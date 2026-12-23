#!/usr/bin/env nextflow
/*
 * v1_2_mapping: corrected-hexaploid, common-marker subset of v1_check_mac.
 *
 * Samples: corrected AABBDD hexaploids shared by the A/B/D/Others panels
 *          (5,036; the 13 corrected AABB and all tetraploid/strangulata
 *          samples are excluded).
 * Sites:   per-arm MAC >= 5 and MAF >= 0.01 recomputed on those samples.
 *
 * Publishes process/v1_2_mapping/chrNNN.plink2.{pgen,pvar,psam} for arms with
 * at least one passing site, plus sample/hexaploid.{keep,summary.tsv},
 * variant/chrNNN.mapping_filter.counts.tsv and
 * logs/chrNNN.mapping_filter.log.
 *
 * Launch from /data/home/tusr1/01projects/vmap4/20stats.genome/71run_v1_2_mapping:
 *   nextflow run /data/home/tusr1/git/script/workflow/Genetics/subworkflows/tmp/v1_2_mapping.nf \
 *     -c /data/home/tusr1/git/script/workflow/Genetics/nextflow.config \
 *     --home_dir /data/home/tusr1/01projects/vmap4 \
 *     --user_dir /data/home/tusr1 \
 *     --src_dir /data/home/tusr1/git/script/src \
 *     --output_dir /data1/dazheng_tusr1/vmap4.VCF.v1 \
 *     --job test_plink --mod v1_2_mapping
 */
nextflow.enable.dsl=2

params.v1_2_mapping_overwrite = false

process mapping_hexaploid_samples {
    tag 'v1_2_mapping hexaploid samples'
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '2 GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/sample", mode: 'copy', overwrite: params.v1_2_mapping_overwrite.toString() == 'true', pattern: "hexaploid.{keep,summary.tsv}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', overwrite: params.v1_2_mapping_overwrite.toString() == 'true', pattern: "hexaploid.log"

    input:
    path a_rows, stageAs: 'filter/A.sample_filter.tsv'
    path b_rows, stageAs: 'filter/B.sample_filter.tsv'
    path d_rows, stageAs: 'filter/D.sample_filter.tsv'
    path o_rows, stageAs: 'filter/Others.sample_filter.tsv'
    path a_remove, stageAs: 'remove/A.v4_ploidy_absent.remove.txt'
    path b_remove, stageAs: 'remove/B.v4_ploidy_absent.remove.txt'
    path d_remove, stageAs: 'remove/D.v4_ploidy_absent.remove.txt'
    path o_remove, stageAs: 'remove/Others.v4_ploidy_absent.remove.txt'

    output:
    path 'hexaploid.keep', emit: keep
    path 'hexaploid.summary.tsv', emit: summary
    path 'hexaploid.log', emit: logs

    script:
    """
    set -euo pipefail
    python - <<'PY' > hexaploid.log 2>&1
import csv
from pathlib import Path

sep = chr(9)
panels = ['A', 'B', 'D', 'Others']
rows_by = {}
hex_by = {}
after_by = {}
removed_by = {}
for p in panels:
    rows = list(csv.DictReader(open(f'filter/{p}.sample_filter.tsv'), delimiter=sep))
    rows_by[p] = rows
    hex_ids = {
        r['merged_taxon'] for r in rows
        if r['keep'] == 'True' and r['ploidy_class'] == 'hexaploid'
    }
    removed = {
        line.split(sep)[1].strip()
        for line in open(f'remove/{p}.v4_ploidy_absent.remove.txt')
        if line.strip()
    }
    hex_by[p] = hex_ids
    removed_by[p] = removed
    after_by[p] = hex_ids - removed
    print(
        f'{p}: rows={len(rows)} keep_true={sum(r["keep"] == "True" for r in rows)} '
        f'hexaploid={len(hex_ids)} corrected_removed={len(hex_ids & removed)} '
        f'after={len(after_by[p])}'
    )

common = set.intersection(*(after_by[p] for p in panels))
assert len(common) == 5036, len(common)
assert common == after_by['D'], (
    len(common), len(after_by['D']), len(common - after_by['D']), len(after_by['D'] - common)
)
order = [r['merged_taxon'] for r in rows_by['A'] if r['merged_taxon'] in common]
assert len(order) == 5036 and len(set(order)) == 5036

with open('hexaploid.keep', 'w') as out:
    out.write('#IID' + chr(10))
    out.write(chr(10).join(order) + chr(10))

with open('hexaploid.summary.tsv', 'w') as out:
    writer = csv.writer(out, delimiter=sep, lineterminator=chr(10))
    writer.writerow([
        'panel', 'n_rows', 'n_keep_true', 'n_ploidy_hexaploid',
        'n_corrected_removed_from_hexaploid', 'n_after_corrected_removal',
        'n_common_kept',
    ])
    for p in panels:
        writer.writerow([
            p, len(rows_by[p]),
            sum(r['keep'] == 'True' for r in rows_by[p]),
            len(hex_by[p]),
            len(hex_by[p] & removed_by[p]),
            len(after_by[p]),
            len(common & after_by[p]),
        ])
    writer.writerow(['common', '', '', '', '', len(common), len(common)])

print(f'SUCCESS common_hexaploid={len(common)}')
PY
    """
}

process mapping_filter_arm {
    tag "${id}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '16 GB'
    maxForks 8
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}", mode: 'copy', overwrite: params.v1_2_mapping_overwrite.toString() == 'true', pattern: "*.plink2.{pgen,psam,pvar}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/variant", mode: 'copy', overwrite: params.v1_2_mapping_overwrite.toString() == 'true', pattern: "*.mapping_filter.counts.tsv"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', overwrite: params.v1_2_mapping_overwrite.toString() == 'true', pattern: "*.mapping_filter.log"

    input:
    tuple val(id), path(pgen, stageAs: 'src/*'), path(pvar, stageAs: 'src/*'),
        path(psam, stageAs: 'src/*'), path(source_counts, stageAs: 'source.counts.tsv'),
        path(keep, stageAs: 'hexaploid.keep')

    output:
    tuple val(id), path("${id}.plink2.pgen"), path("${id}.plink2.psam"),
        path("${id}.plink2.pvar"), optional: true, emit: pfiles
    path("${id}.mapping_filter.counts.tsv"), emit: counts
    path("${id}.mapping_filter.log"), emit: logs

    script:
    """
    set -euo pipefail

    ID="${id}" python - <<'PY'
import csv
import os
from pathlib import Path

id = os.environ['ID']
sep = chr(9)
keep = [
    line.strip() for line in open('hexaploid.keep')
    if line.strip() and not line.startswith('#')
]
psam_ids = set()
with open(f'src/{id}.plink2.psam') as handle:
    for line in handle:
        if line.startswith('#'):
            continue
        psam_ids.add(line.split(sep)[0])
assert len(keep) == 5036 and len(set(keep)) == 5036
missing = set(keep) - psam_ids
assert not missing, f'missing keep samples in {id}: {len(missing)}'
print(f'keep={len(keep)} source_samples={len(psam_ids)}')
PY

    set +e
    plink2 --pfile src/${id}.plink2 \\
        --keep hexaploid.keep \\
        --mac 5 \\
        --maf 0.01 \\
        --make-pgen pvar-cols=xheader \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${id}.plink2
    STATUS=\$?
    set -e

    ID="${id}" STATUS="\$STATUS" python - <<'PY'
import csv
import os
import re
from pathlib import Path

id = os.environ['ID']
sep = chr(9)
status = int(os.environ['STATUS'])
log_text = Path(f'{id}.plink2.log').read_text()
n_input = int(re.search(r'([0-9]+) variants loaded from', log_text).group(1))
n_samples = int(re.search(r'--keep: ([0-9]+) samples remaining', log_text).group(1))
remaining = re.search(r'([0-9]+) variants remaining after main filters', log_text)
n_pass = int(remaining.group(1)) if remaining else 0
removed = re.search(r'([0-9]+) variants removed due to allele frequency threshold', log_text)
if removed:
    assert int(removed.group(1)) == n_input - n_pass
if n_pass == 0:
    assert 'No variants remaining after main filters' in log_text, status
else:
    assert status == 0, status

rows = list(csv.DictReader(open('source.counts.tsv'), delimiter=sep))
assert len(rows) == 1 and rows[0]['chrom'] == id, rows
assert int(rows[0]['n_snp_keep80']) == n_input, (rows[0]['n_snp_keep80'], n_input)
assert n_samples == 5036, n_samples

if n_pass > 0:
    for ext in ('pgen', 'pvar', 'psam'):
        path = Path(f'{id}.plink2.{ext}')
        assert path.is_file() and path.stat().st_size > 0, path
else:
    assert status == 13, status
    assert not Path(f'{id}.plink2.pvar').exists(), 'unexpected pvar for zero-pass arm'

with open(f'{id}.mapping_filter.counts.tsv', 'w') as out:
    writer = csv.writer(out, delimiter=sep, lineterminator=chr(10))
    writer.writerow([
        'chrom', 'sub_genome', 'n_input', 'n_pass', 'n_removed',
        'n_samples', 'mac_min', 'maf_min',
    ])
    writer.writerow([
        id, rows[0]['sub_genome'], n_input, n_pass, n_input - n_pass,
        n_samples, 5, 0.01,
    ])
print(f'SUCCESS {id}: input={n_input} pass={n_pass} removed={n_input - n_pass} samples={n_samples}')
PY

    mv ${id}.plink2.log ${id}.mapping_filter.log
    """
}

workflow {
    if (params.mod != 'v1_2_mapping') error 'Expected --mod v1_2_mapping'
    if (!params.output_dir || !params.job || !params.user_dir) {
        error 'v1_2_mapping: --output_dir, --job, and --user_dir are required'
    }
    def base = "${params.output_dir}/${params.job}/process"
    def sample_dir = "${base}/v1_filtered/sample"
    def v4_sample_dir = "${base}/v4_filtered/sample"

    mapping_hexaploid_samples(
        file("${sample_dir}/A.sample_filter.tsv", checkIfExists: true),
        file("${sample_dir}/B.sample_filter.tsv", checkIfExists: true),
        file("${sample_dir}/D.sample_filter.tsv", checkIfExists: true),
        file("${sample_dir}/Others.sample_filter.tsv", checkIfExists: true),
        file("${v4_sample_dir}/A.v4_ploidy_absent.remove.txt", checkIfExists: true),
        file("${v4_sample_dir}/B.v4_ploidy_absent.remove.txt", checkIfExists: true),
        file("${v4_sample_dir}/D.v4_ploidy_absent.remove.txt", checkIfExists: true),
        file("${v4_sample_dir}/Others.v4_ploidy_absent.remove.txt", checkIfExists: true),
    )

    def source = "${base}/v1_check_mac"
    def arms = Channel.fromList((0..43).toList()).map { n ->
        def id = String.format('chr%03d', n)
        tuple(
            id,
            file("${source}/${id}.plink2.pgen", checkIfExists: true),
            file("${source}/${id}.plink2.pvar", checkIfExists: true),
            file("${source}/${id}.plink2.psam", checkIfExists: true),
            file("${source}/variant/${id}.counts.tsv", checkIfExists: true),
        )
    }
    mapping_filter_arm(arms.combine(mapping_hexaploid_samples.out.keep))
}
