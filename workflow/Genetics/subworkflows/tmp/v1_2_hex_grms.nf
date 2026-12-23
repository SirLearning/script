#!/usr/bin/env nextflow
/*
 * Build four sensitivity/purpose GRMs on v1_2_hex (5,036 hexaploids, A+B+D
 * autosomal arms chr001-chr042):
 *   1. GRM_MAF05_LD02 : MAF >= 0.05, geno <= 0.02, mind <= 0.05, LD r2 < 0.2
 *   2. GRM_MAF01_LD02 : MAF >= 0.01, geno <= 0.02, mind <= 0.05, LD r2 < 0.2
 *   3. GRM_MAF01_LD05 : MAF >= 0.01, geno <= 0.02, mind <= 0.05, LD r2 < 0.5
 *   4. GRM_MAF01_all  : MAF >= 0.01, geno <= 0.02, mind <= 0.05, no LD pruning
 *
 * Publishes GCTA-format GRMs under process/v1_2_hex/grm/ and summary tables.
 */
nextflow.enable.dsl=2

params.mod = 'v1_2_hex'
params.grm_geno = 0.02
params.grm_mind = 0.05
params.grm_ld_window = 500
params.grm_ld_step = 50
params.grm_overwrite = false

process prepare_grm_arm_beds {
    tag "grm-prep ${id}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 4
    memory '16 GB'
    maxForks 8
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/grm/logs", mode: 'copy', overwrite: params.grm_overwrite.toString() == 'true', pattern: "${id}.grm_prep.counts.tsv"

    input:
    tuple val(id), path(pgen, stageAs: 'src/*'), path(psam, stageAs: 'src/*'), path(pvar, stageAs: 'src/*')

    output:
    tuple val(id), path("${id}.base.bed"), path("${id}.base.bim"), path("${id}.base.fam"), optional: true, emit: base_beds
    tuple val('GRM_MAF01_all'), val(id), path("${id}.base.bed"), path("${id}.base.bim"), path("${id}.base.fam"), optional: true, emit: maf01_all
    tuple val('GRM_MAF01_LD05'), val(id), path("${id}.ld05.bed"), path("${id}.ld05.bim"), path("${id}.ld05.fam"), optional: true, emit: maf01_ld05
    tuple val('GRM_MAF01_LD02'), val(id), path("${id}.ld02.bed"), path("${id}.ld02.bim"), path("${id}.ld02.fam"), optional: true, emit: maf01_ld02
    tuple val('GRM_MAF05_LD02'), val(id), path("${id}.maf05_ld02.bed"), path("${id}.maf05_ld02.bim"), path("${id}.maf05_ld02.fam"), optional: true, emit: maf05_ld02
    path "${id}.grm_prep.counts.tsv", emit: counts

    script:
    """
    set -euo pipefail

    # Base QC: MAF >= 0.01, SNP missing <= 0.02
    set +e
    plink2 --pfile src/${id}.plink2 \\
        --allow-extra-chr \\
        --maf 0.01 \\
        --geno ${params.grm_geno} \\
        --set-all-var-ids '@:#' \\
        --make-bed \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${id}.base
    STATUS=\$?
    set -e

    n_base=0
    n_ld05=0
    n_ld02=0
    n_maf05_ld02=0

    if [[ "\${STATUS}" -eq 0 && -s ${id}.base.bim ]]; then
        n_base=\$(wc -l < ${id}.base.bim)

        # LD r2 < 0.5 at MAF >= 0.01
        plink2 --bfile ${id}.base --allow-extra-chr \\
            --indep-pairwise ${params.grm_ld_window} ${params.grm_ld_step} 0.5 \\
            --threads ${task.cpus} --memory ${task.memory.toMega()} --out ${id}.ld05_list
        if [[ -s ${id}.ld05_list.prune.in ]]; then
            plink2 --bfile ${id}.base --allow-extra-chr --extract ${id}.ld05_list.prune.in \\
                --make-bed --threads ${task.cpus} --memory ${task.memory.toMega()} --out ${id}.ld05
            n_ld05=\$(wc -l < ${id}.ld05.bim)
        fi

        # LD r2 < 0.2 at MAF >= 0.01
        plink2 --bfile ${id}.base --allow-extra-chr \\
            --indep-pairwise ${params.grm_ld_window} ${params.grm_ld_step} 0.2 \\
            --threads ${task.cpus} --memory ${task.memory.toMega()} --out ${id}.ld02_list
        if [[ -s ${id}.ld02_list.prune.in ]]; then
            plink2 --bfile ${id}.base --allow-extra-chr --extract ${id}.ld02_list.prune.in \\
                --make-bed --threads ${task.cpus} --memory ${task.memory.toMega()} --out ${id}.ld02
            n_ld02=\$(wc -l < ${id}.ld02.bim)
        fi

        # MAF >= 0.05 + LD r2 < 0.2
        set +e
        plink2 --bfile ${id}.base --allow-extra-chr --maf 0.05 \\
            --indep-pairwise ${params.grm_ld_window} ${params.grm_ld_step} 0.2 \\
            --threads ${task.cpus} --memory ${task.memory.toMega()} --out ${id}.maf05_ld02_list
        STATUS_M05=\$?
        set -e
        if [[ "\${STATUS_M05}" -eq 0 && -s ${id}.maf05_ld02_list.prune.in ]]; then
            plink2 --bfile ${id}.base --allow-extra-chr --extract ${id}.maf05_ld02_list.prune.in \\
                --make-bed --threads ${task.cpus} --memory ${task.memory.toMega()} --out ${id}.maf05_ld02
            n_maf05_ld02=\$(wc -l < ${id}.maf05_ld02.bim)
        fi
    fi

    printf 'chrom\\tn_maf01_all\\tn_maf01_ld05\\tn_maf01_ld02\\tn_maf05_ld02\\n' > ${id}.grm_prep.counts.tsv
    printf '%s\\t%s\\t%s\\t%s\\t%s\\n' '${id}' "\${n_base}" "\${n_ld05}" "\${n_ld02}" "\${n_maf05_ld02}" >> ${id}.grm_prep.counts.tsv
    """
}

process build_purpose_grm {
    tag "grm ${label}"
    conda "${params.user_dir}/miniconda3/envs/stats"
    cpus 16
    memory '64 GB'
    maxForks 1
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/grm", mode: 'copy', overwrite: params.grm_overwrite.toString() == 'true', pattern: "${label}.grm.{bin,N.bin,id}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/grm", mode: 'copy', overwrite: params.grm_overwrite.toString() == 'true', pattern: "${label}.grm.summary.tsv"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/grm/logs", mode: 'copy', overwrite: params.grm_overwrite.toString() == 'true', pattern: "${label}.grm.log"

    input:
    tuple val(label), path(beds), path(bims), path(fams)

    output:
    tuple val(label), path("${label}.grm.bin"), path("${label}.grm.N.bin"), path("${label}.grm.id"), emit: grm
    path "${label}.grm.summary.tsv", emit: summary
    path "${label}.grm.log", emit: logs

    script:
    """
    set -euo pipefail
    exec > ${label}.grm.log 2>&1
    t0=\$(date +%s)

    for b in *.bed; do
        stem="\${b%.bed}"
        echo "\${PWD}/\${stem}.bed \${PWD}/\${stem}.bim \${PWD}/\${stem}.fam"
    done | sort > merge_list.txt

    plink --merge-list merge_list.txt --allow-extra-chr --make-bed --out ${label}.merged

    # Apply sample missingness filter (--mind) on the merged autosomal set,
    # then compute GCTA-format GRM with PLINK2.
    plink2 --bfile ${label}.merged \\
        --allow-extra-chr \\
        --mind ${params.grm_mind} \\
        --make-grm-bin meanimpute \\
        --threads ${task.cpus} \\
        --memory ${task.memory.toMega()} \\
        --out ${label}

    n_markers=\$(wc -l < ${label}.merged.bim)
    n_samples=\$(wc -l < ${label}.grm.id)
    grm_bytes=\$(stat -c %s ${label}.grm.bin)
    test "\${grm_bytes}" -eq \$(( n_samples * (n_samples + 1) / 2 * 4 ))

    t1=\$(date +%s)
    elapsed=\$(( t1 - t0 ))
    printf 'grm_label\\tn_samples\\tn_markers\\tmind_max\\tgeno_max\\tld_window\\tld_step\\telapsed_sec\\n' > ${label}.grm.summary.tsv
    printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' '${label}' "\${n_samples}" "\${n_markers}" '${params.grm_mind}' '${params.grm_geno}' '${params.grm_ld_window}' '${params.grm_ld_step}' "\${elapsed}" >> ${label}.grm.summary.tsv
    """
}

workflow {
    if (!params.output_dir || !params.job || !params.user_dir) {
        error 'v1_2_hex_grms: --output_dir, --job, and --user_dir are required'
    }
    def source_dir = "${params.output_dir}/${params.job}/process/${params.mod}"
    def arms = Channel.fromList((1..42).toList()).map { n ->
        def id = String.format('chr%03d', n)
        tuple(
            id,
            file("${source_dir}/${id}.plink2.pgen", checkIfExists: true),
            file("${source_dir}/${id}.plink2.psam", checkIfExists: true),
            file("${source_dir}/${id}.plink2.pvar", checkIfExists: true),
        )
    }

    prepare_grm_arm_beds(arms)

    def grouped = prepare_grm_arm_beds.out.maf01_all
        .mix(
            prepare_grm_arm_beds.out.maf01_ld05,
            prepare_grm_arm_beds.out.maf01_ld02,
            prepare_grm_arm_beds.out.maf05_ld02,
        )
        .groupTuple(by: 0)
        .map { label, ids, beds, bims, fams -> tuple(label, beds, bims, fams) }

    build_purpose_grm(grouped)
}
