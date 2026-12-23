#!/usr/bin/env nextflow
/*
 * Create v1_1_cross and v1_2_hex subsets from v1_phylo_all (MAC >= 1) and run
 * coarse population-structure PCA (MAF >= 0.05, LD pruning r2 = 0.2).
 *
 * Subsets:
 *   v1_1_cross: hexaploids (incl. wj_) + VMap3 tetraploids (AB_, DE, Du, WE)
 *               + Strangulata (D_ with ddLineage L2* or L3*); MAC >= 1.
 *   v1_2_hex:   hexaploids (incl. wj_) only; MAC >= 1.
 *
 * PCA filtering (per arm first, then merged per subgenome A/B/D/Others, plus
 * whole-genome ABD for v1_2_hex):
 *   --maf 0.05 --indep-pairwise <window> <step> 0.2
 *   Uses all pruned sites by default (--pca_thin_count 0); logs site counts and
 *   runtime so thinning is only applied if explicitly requested.
 */
nextflow.enable.dsl=2

params.source_mod = 'v1_phylo_all'
params.subset_mod = 'all'       // 'all', 'v1_1_cross', or 'v1_2_hex'
params.run_pca = true
params.pca_maf = 0.05
params.pca_ld_window = 500
params.pca_ld_step = 50
params.pca_ld_r2 = 0.2
params.pca_pc_num = 20
params.pca_thin_count = 0       // 0 = use all LD-pruned sites (no thinning)
params.germplasm = null
params.overwrite = false

def subgenomeForArm(int n) {
    if (n == 0 || n > 42) return 'Others'
    return ['A', 'A', 'B', 'B', 'D', 'D'][(n - 1) % 6]
}

process build_subset_keep {
    tag "${subset}:${sg}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 1
    memory '4 GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${subset}/sample", mode: 'copy', overwrite: params.overwrite.toString() == 'true', pattern: "${sg}.{keep,sample_counts.tsv}"

    input:
    tuple val(subset), val(sg), path(rep_psam, stageAs: 'rep.psam')
    path germplasm_json

    output:
    tuple val(subset), val(sg), path("${sg}.keep"), emit: keep
    path "${sg}.sample_counts.tsv", emit: counts

    script:
    """
    set -euo pipefail
    PYTHONPATH="${params.src_dir}/python:\${PYTHONPATH:-}" python - <<'PY'
import csv
from pathlib import Path
from genetics.genomics.sample.phylo_subset import (
    load_germplasm_index,
    read_psam_ids,
    select_subset_samples,
)

idx = load_germplasm_index(Path('${germplasm_json}'))
psam_ids = read_psam_ids(Path('rep.psam'))
kept, counts = select_subset_samples(psam_ids, idx, '${subset}')
assert len(kept) > 0, f'No samples kept for ${subset} ${sg}'

with open('${sg}.keep', 'w', encoding='utf-8') as out:
    out.write('#IID\\n')
    out.write('\\n'.join(kept) + '\\n')

with open('${sg}.sample_counts.tsv', 'w', encoding='utf-8') as out:
    writer = csv.writer(out, delimiter='\\t', lineterminator='\\n')
    writer.writerow(['subset', 'subgenome', 'input_total', 'kept_total', 'hexaploid', 'tetraploid', 'strangulata_L23', 'excluded'])
    writer.writerow([
        '${subset}', '${sg}',
        counts.get('input_total', 0),
        counts.get('kept_total', 0),
        counts.get('hexaploid', 0),
        counts.get('tetraploid', 0),
        counts.get('strangulata_L23', 0),
        counts.get('excluded', 0),
    ])
PY
    """
}

process filter_subset_arm {
    tag "${subset}:${id}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '16 GB'
    maxForks 8
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${subset}", mode: 'copy', overwrite: params.overwrite.toString() == 'true', pattern: "${id}.plink2.{pgen,psam,pvar}"
    publishDir "${params.output_dir}/${params.job}/process/${subset}/variant", mode: 'copy', overwrite: params.overwrite.toString() == 'true', pattern: "${id}.mac1.counts.tsv"
    publishDir "${params.output_dir}/${params.job}/process/${subset}/logs", mode: 'copy', overwrite: params.overwrite.toString() == 'true', pattern: "${id}.mac1.log"

    input:
    tuple val(subset), val(sg), val(id), path(pgen, stageAs: 'src/*'), path(pvar, stageAs: 'src/*'), path(psam, stageAs: 'src/*'), path(keep, stageAs: 'arm.keep')

    output:
    tuple val(subset), val(sg), val(id), path("${id}.plink2.pgen"), path("${id}.plink2.psam"), path("${id}.plink2.pvar"), optional: true, emit: pfiles
    path "${id}.mac1.counts.tsv", emit: counts
    path "${id}.mac1.log", emit: logs

    script:
    """
    set -euo pipefail
    set +e
    plink2 --pfile src/${id}.plink2 \\
        --keep arm.keep \\
        --mac 1 \\
        --make-pgen pvar-cols=xheader \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${id}.plink2
    STATUS=\$?
    set -e

    STATUS="\$STATUS" python - <<'PY'
import csv, os, re
from pathlib import Path

status = int(os.environ['STATUS'])
log_text = Path('${id}.plink2.log').read_text()
n_input = int(re.search(r'([0-9]+) variants loaded from', log_text).group(1))
n_samples = int(re.search(r'--keep: ([0-9]+) samples remaining', log_text).group(1))
m_pass = re.search(r'([0-9]+) variants remaining after main filters', log_text)
n_pass = int(m_pass.group(1)) if m_pass else 0
if n_pass == 0:
    assert 'No variants remaining after main filters' in log_text, status
else:
    assert status == 0, status

with open('${id}.mac1.counts.tsv', 'w', encoding='utf-8') as out:
    writer = csv.writer(out, delimiter='\\t', lineterminator='\\n')
    writer.writerow(['subset', 'subgenome', 'chrom', 'n_samples', 'n_input', 'n_pass_mac1', 'n_removed'])
    writer.writerow(['${subset}', '${sg}', '${id}', n_samples, n_input, n_pass, n_input - n_pass])
PY
    mv ${id}.plink2.log ${id}.mac1.log
    """
}

process prune_arm_for_pca {
    tag "pca-prune ${subset}:${id}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '16 GB'
    maxForks 8
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${subset}/pca/prune", mode: 'copy', overwrite: params.overwrite.toString() == 'true', pattern: "${id}.pca_prune.{prune.in,counts.tsv}"
    publishDir "${params.output_dir}/${params.job}/process/${subset}/logs", mode: 'copy', overwrite: params.overwrite.toString() == 'true', pattern: "${id}.pca_prune.log"

    input:
    tuple val(subset), val(sg), val(id), path(pgen, stageAs: 'src/*'), path(psam, stageAs: 'src/*'), path(pvar, stageAs: 'src/*')

    output:
    tuple val(subset), val(sg), val(id), path("${id}.pruned.bed"), path("${id}.pruned.bim"), path("${id}.pruned.fam"), optional: true, emit: beds
    path "${id}.pca_prune.prune.in", optional: true, emit: prune_in
    path "${id}.pca_prune.counts.tsv", emit: counts
    path "${id}.pca_prune.log", emit: logs

    script:
    """
    set -euo pipefail
    set +e
    plink2 --pfile src/${id}.plink2 \\
        --allow-extra-chr \\
        --maf ${params.pca_maf} \\
        --indep-pairwise ${params.pca_ld_window} ${params.pca_ld_step} ${params.pca_ld_r2} \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${id}.pca_prune
    STATUS=\$?
    set -e

    n_pruned=0
    if [[ -s ${id}.pca_prune.prune.in ]]; then
        n_pruned=\$(wc -l < ${id}.pca_prune.prune.in)
    fi

    if [[ "\${n_pruned}" -gt 0 ]]; then
        plink2 --pfile src/${id}.plink2 \\
            --allow-extra-chr \\
            --extract ${id}.pca_prune.prune.in \\
            --set-all-var-ids '@:#' \\
            --make-bed \\
            --threads ${task.cpus} \\
            --memory ${task.memory.toMega()} \\
            --out ${id}.pruned
    else
        echo "No pruned variants for ${subset}:${id} (status=\${STATUS})" >> ${id}.pca_prune.log
    fi

    N_PRUNED="\${n_pruned}" python - <<'PY'
import csv, os, re
from pathlib import Path

log_text = Path('${id}.pca_prune.log').read_text()
m_in = re.search(r'([0-9]+) variants loaded from', log_text)
n_input = int(m_in.group(1)) if m_in else 0
n_pruned = int(os.environ['N_PRUNED'])
with open('${id}.pca_prune.counts.tsv', 'w', encoding='utf-8') as out:
    writer = csv.writer(out, delimiter='\\t', lineterminator='\\n')
    writer.writerow(['subset', 'subgenome', 'chrom', 'n_input_mac1', 'n_pruned_pca', 'maf_min', 'ld_window', 'ld_step', 'ld_r2'])
    writer.writerow(['${subset}', '${sg}', '${id}', n_input, n_pruned, '${params.pca_maf}', '${params.pca_ld_window}', '${params.pca_ld_step}', '${params.pca_ld_r2}'])
PY
    """
}

process run_subgenome_pca {
    tag "pca ${subset}:${group}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '64 GB'
    maxForks 2
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${subset}/pca", mode: 'copy', overwrite: params.overwrite.toString() == 'true', pattern: "${group}.pca.{eigenvec,eigenval,sites_summary.tsv}"
    publishDir "${params.output_dir}/${params.job}/process/${subset}/logs", mode: 'copy', overwrite: params.overwrite.toString() == 'true', pattern: "${group}.pca.log"

    input:
    tuple val(subset), val(group), path(beds), path(bims), path(fams)

    output:
    tuple val(subset), val(group), path("${group}.pca.eigenvec"), path("${group}.pca.eigenval"), emit: pca
    path "${group}.pca.sites_summary.tsv", emit: summary
    path "${group}.pca.log", emit: logs

    script:
    """
    set -euo pipefail
    exec > ${group}.pca.log 2>&1
    t0=\$(date +%s)

    for b in *.pruned.bed; do
        stem="\${b%.bed}"
        echo "\${PWD}/\${stem}.bed \${PWD}/\${stem}.bim \${PWD}/\${stem}.fam"
    done | sort > merge_list.txt

    n_files=\$(wc -l < merge_list.txt)
    if [[ "\${n_files}" -eq 1 ]]; then
        first_stem=\$(awk '{print \$1}' merge_list.txt | sed 's/\\.bed\$//')
        plink2 --bfile "\${first_stem}" --allow-extra-chr --make-pgen --threads ${task.cpus} --out ${group}.merged
    else
        plink --merge-list merge_list.txt --allow-extra-chr --make-bed --out ${group}.merged_bed
        plink2 --bfile ${group}.merged_bed --allow-extra-chr --make-pgen --threads ${task.cpus} --out ${group}.merged
    fi

    n_sites=\$(( \$(wc -l < ${group}.merged.pvar) - 1 ))
    n_samples=\$(( \$(wc -l < ${group}.merged.psam) - 1 ))
    echo "Merged pruned sites: \${n_sites}, samples: \${n_samples}"

    thin_flag=""
    thin_count="${params.pca_thin_count}"
    if [[ "\${thin_count}" -gt 0 && "\${n_sites}" -gt "\${thin_count}" ]]; then
        thin_flag="--thin-count \${thin_count} --seed 42"
        echo "Applying explicit --thin-count \${thin_count}"
    else
        echo "Using full pruned site set (\${n_sites} sites, no thinning)"
    fi

    plink2 --pfile ${group}.merged \\
        --allow-extra-chr \\
        \${thin_flag} \\
        --pca approx ${params.pca_pc_num} \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${group}.pca

    t1=\$(date +%s)
    elapsed=\$(( t1 - t0 ))
    printf 'subset\\tgroup\\tn_samples\\tn_pruned_sites\\tthin_count\\tpc_num\\telapsed_sec\\n' > ${group}.pca.sites_summary.tsv
    printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' '${subset}' '${group}' "\${n_samples}" "\${n_sites}" "\${thin_count}" '${params.pca_pc_num}' "\${elapsed}" >> ${group}.pca.sites_summary.tsv
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.user_dir || !params.src_dir || !params.home_dir) {
        error 'v1_phylo_all_subsets_pca: --output_dir, --job, --user_dir, --src_dir, and --home_dir are required'
    }

    def source_dir = "${params.output_dir}/${params.job}/process/${params.source_mod}"
    def germplasm_file = file(
        params.germplasm ?: "${params.home_dir}/00data/07germplasm/anno_merged_layer2_germplasm.json",
        checkIfExists: true,
    )

    def subsets = params.subset_mod == 'all'
        ? ['v1_1_cross', 'v1_2_hex']
        : [params.subset_mod.toString()]

    // Representative psam per subgenome (A: chr001, B: chr003, D: chr005, Others: chr000)
    def rep_arms = [A: 'chr001', B: 'chr003', D: 'chr005', Others: 'chr000']
    def keep_inputs = Channel.fromList(subsets).flatMap { sub ->
        rep_arms.collect { sg, arm ->
            tuple(sub, sg, file("${source_dir}/${arm}.plink2.psam", checkIfExists: true))
        }
    }
    build_subset_keep(keep_inputs, germplasm_file)

    def arm_inputs = Channel.fromList(subsets).flatMap { sub ->
        (0..43).collect { n ->
            def id = String.format('chr%03d', n)
            def sg = subgenomeForArm(n)
            tuple(
                sub, sg, id,
                file("${source_dir}/${id}.plink2.pgen", checkIfExists: true),
                file("${source_dir}/${id}.plink2.pvar", checkIfExists: true),
                file("${source_dir}/${id}.plink2.psam", checkIfExists: true),
            )
        }
    }

    def paired_arms = arm_inputs
        .map { sub, sg, id, pgen, pvar, psam -> tuple([sub, sg], id, pgen, pvar, psam) }
        .combine(
            build_subset_keep.out.keep.map { sub, sg, keep -> tuple([sub, sg], keep) },
            by: 0,
        )
        .map { key, id, pgen, pvar, psam, keep -> tuple(key[0], key[1], id, pgen, pvar, psam, keep) }

    filter_subset_arm(paired_arms)

    if (params.run_pca.toString() == 'true') {
        prune_arm_for_pca(filter_subset_arm.out.pfiles)

        def subgenome_groups = prune_arm_for_pca.out.beds
            .map { sub, sg, id, bed, bim, fam -> tuple([sub, sg], bed, bim, fam) }
            .groupTuple(by: 0)
            .map { key, beds, bims, fams -> tuple(key[0], key[1], beds, bims, fams) }

        def hex_abd_group = prune_arm_for_pca.out.beds
            .filter { sub, sg, id, bed, bim, fam -> sub == 'v1_2_hex' && sg in ['A', 'B', 'D'] }
            .map { sub, sg, id, bed, bim, fam -> tuple([sub, 'ABD'], bed, bim, fam) }
            .groupTuple(by: 0)
            .map { key, beds, bims, fams -> tuple(key[0], key[1], beds, bims, fams) }

        run_subgenome_pca(subgenome_groups.mix(hex_abd_group))
    }
}
