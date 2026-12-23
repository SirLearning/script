nextflow.enable.dsl=2

/*
 * ADMIXTURE ancestry estimation.
 *
 * prep_admixture_bed       pgen -> bed, with numeric chromosome codes because
 *                          ADMIXTURE rejects names like chr1A
 * run_admixture            one task per (K, seed); CV error is requested every
 *                          run so the whole K sweep arrives with its own criterion
 * collect_admixture        parse all runs, keep the best seed per K, align
 *                          components across K, plot bars and the CV curve
 *
 * Launch: partial_router.nf --partial_task popstruct_admixture --mod popstruct_wap
 */

process prep_admixture_bed {
    tag "admixture prep: ${id}"
    label 'cpus_8'
    memory '32.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/admixture/input", mode: 'copy', pattern: "*.{bim,fam,map.tsv,log}"

    input:
    tuple val(id), path(pgen), path(psam), path(pvar), path(prune_in)
    path keep_file

    output:
    tuple val(id), path("${id}.bed"), path("${id}.fam"), path("${id}.bim"), emit: bed
    path("${id}.fam"), emit: fam
    path("${id}.bim_chrom.map.tsv"), emit: chrom_map
    path("${id}.prep.log"), emit: logs

    script:
    """
    set -euo pipefail
    exec > ${id}.prep.log 2>&1

    plink2 --pfile ${id} \\
        --extract ${prune_in} \\
        --keep ${keep_file} \\
        --make-bed \\
        --allow-extra-chr \\
        --threads ${task.cpus} \\
        --out raw

    # ADMIXTURE needs integer chromosome codes; recode only this copy.
    python - <<'PY'
    import sys
    sys.path.insert(0, "${params.src_dir}/python")
    from genetics.genomics.population.bim import recode_bim_chrom
    recode_bim_chrom("raw.bim", "${id}.bim", "${id}.bim_chrom.map.tsv")
    PY
    cp raw.bed ${id}.bed
    cp raw.fam ${id}.fam

    echo "samples:\$(( \$(wc -l < ${id}.fam) ))"
    echo "variants:\$(( \$(wc -l < ${id}.bim) ))"
    """
}

process run_admixture {
    tag "admixture K=${k} seed=${seed}"
    label 'cpus_4'
    cpus 4
    memory '16.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"

    input:
    tuple val(id), path(bed), path(fam), path(bim), val(k), val(seed), val(cv_folds)

    output:
    // The seed must be in the filename: five seeds of the same K would otherwise
    // all emit wap.wholegenome.2.Q and collide when staged together.
    tuple val(k), val(seed), path("${id}.k${k}.seed${seed}.Q"), path("${id}.k${k}.seed${seed}.P"), emit: q
    path("admixture.k${k}.seed${seed}.log"), emit: logs

    script:
    """
    set -euo pipefail

    # --cv is requested on every run so each K arrives with its own CV error
    # rather than needing a second pass. ADMIXTURE requires the thread count
    # attached to the flag (-j4, not "-j 4"); the spaced form is silently
    # mis-parsed and falls through to the usage message.
    admixture --cv=${cv_folds} -s ${seed} -j${task.cpus} ${bed} ${k} \\
        > admixture.k${k}.seed${seed}.log 2>&1

    # ADMIXTURE writes <input>.<K>.Q / .P; rename so every (K, seed) pair has a
    # distinct name before the files are collected.
    mv ${bed.baseName}.${k}.Q ${id}.k${k}.seed${seed}.Q
    mv ${bed.baseName}.${k}.P ${id}.k${k}.seed${seed}.P

    grep -a 'CV error' admixture.k${k}.seed${seed}.log
    grep -a 'loglikelihood' admixture.k${k}.seed${seed}.log | tail -1
    """
}

process collect_admixture {
    tag "admixture summary: ${id}"
    label 'cpus_2'
    cpus 4
    memory '16.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/plots/admixture", mode: 'copy', pattern: "*.png"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    val id
    path meta_tsv
    path fam
    path q_files   // every <id>.k<K>.seed<S>.Q from the sweep
    path log_files  // every admixture.k<K>.seed<S>.log
    val group_col

    output:
    path "*.tsv", emit: info
    path "*.png", emit: plots
    path "${id}.admixture.summary.log", emit: logs

    script:
    """
    #!/usr/bin/env python
    import re
    import sys
    from pathlib import Path

    sys.stdout = open("${id}.admixture.summary.log", "w")
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.population.admixture import run_admixture_summary

    # Q files are named <id>.k<K>.seed<S>.Q so each (K, seed) pair is unique.
    q_paths = {}
    pattern = re.compile(r"\\.k(\\d+)\\.seed(\\d+)\\.Q\$")
    for path in sorted(Path(".").glob("*.Q")):
        match = pattern.search(path.name)
        if match:
            q_paths[(int(match.group(1)), int(match.group(2)))] = str(path)
    logs = sorted(str(p) for p in Path(".").glob("admixture.k*.seed*.log"))
    if not q_paths or not logs:
        raise SystemExit(f"no Q/LOG inputs: {len(q_paths)} Q, {len(logs)} logs")

    run_admixture_summary(
        run_logs=logs,
        q_paths=q_paths,
        fam_path="${fam}",
        meta_path="${meta_tsv}",
        prefix="${id}",
        group_col="${group_col}",
    )
    """
}
