nextflow.enable.dsl=2

/*
 * Population-structure genotypes and PCA.
 *
 * Stage 1 (prepare_popstruct_meta) is metadata only. Stage 2 takes the
 * published per-subgenome pfiles and does the whole-genome step:
 *
 *   merge_subgenome_pfile  A/B/D/Others -> one pfile (linear vmap4 chromosomes,
 *                          so plink2 sees 21 chromosomes, not 45)
 *   prune_popstruct_pfile  --maf / --geno / --indep-pairwise keep list
 *   pca_popstruct_pfile    --pca approx on the pruned set
 *
 * The pruned list is published alongside the PCA so ADMIXTURE and the tree can
 * reuse the identical site set instead of re-deriving it.
 *
 * Launch: partial_router.nf --partial_task popstruct_structure --mod popstruct_wap
 */

process merge_popstruct_pfile {
    tag "popstruct merge: ${id}"
    label 'cpus_8'
    memory '48.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/merge", mode: 'copy', pattern: "*.{pgen,psam,pvar}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    val id
    path merge_list  // one line per subgenome: bed, bim, fam

    output:
    tuple val(id), path("${id}.pgen"), path("${id}.psam"), path("${id}.pvar"), emit: pfile
    path("${id}.merge.log"), emit: logs

    script:
    """
    set -euo pipefail
    exec > ${id}.merge.log 2>&1

    # plink2 --pmerge-list cannot do this merge: it requires every fileset to
    # have the same chromosome order, and the A/B/D subgenomes are by definition
    # different chromosomes (it errors with "Non-concatenating --pmerge[-list]").
    # PLINK 1.9 --merge-list is the supported path for a disjoint variant union
    # with identical samples, so merge the bed triplets first, then convert.
    #
    # The per-subgenome .bim IDs are <chr_index>-<pos> and repeat across
    # subgenomes, so rewrite them to chrom:pos while converting; without that,
    # downstream --extract by ID would hit the wrong variant.
    plink --merge-list ${merge_list} \\
        --allow-extra-chr \\
        --make-bed \\
        --out merged

    plink2 --bfile merged \\
        --set-all-var-ids '@:#' \\
        --make-pgen \\
        --allow-extra-chr \\
        --threads ${task.cpus} \\
        --out ${id}

    echo "merged variants:\$(( \$(wc -l < ${id}.pvar) - 1 ))"
    echo "merged samples:\$(( \$(wc -l < ${id}.psam) - 1 ))"
    """
}

process prune_popstruct_pfile {
    tag "popstruct prune: ${id}"
    label 'cpus_8'
    memory '48.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/prune", mode: 'copy', pattern: "*.prune.*"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(id), path(pgen), path(psam), path(pvar)
    path keep_file
    val maf
    val geno
    val window
    val step
    val r2

    output:
    tuple val(id), path("${id}.prune.prune.in"), emit: pruned
    path("${id}.prune.log"), emit: logs

    script:
    """
    set -euo pipefail
    exec > ${id}.prune.log 2>&1

    if [ -s ${keep_file} ]; then
        plink2 --pfile ${id} \\
            --keep ${keep_file} \\
            --maf ${maf} \\
            --geno ${geno} \\
            --indep-pairwise ${window} ${step} ${r2} \\
            --allow-extra-chr \\
            --threads ${task.cpus} \\
            --out ${id}.prune
    else
        plink2 --pfile ${id} \\
            --maf ${maf} \\
            --geno ${geno} \\
            --indep-pairwise ${window} ${step} ${r2} \\
            --allow-extra-chr \\
            --threads ${task.cpus} \\
            --out ${id}.prune
    fi

    echo "pruned sites:\$(wc -l < ${id}.prune.prune.in)"
    """
}

process pca_popstruct_pfile {
    tag "popstruct pca: ${id}"
    label 'cpus_8'
    memory '64.GB'
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/pca", mode: 'copy', pattern: "*.{eigenvec,eigenval,acount}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"

    input:
    tuple val(id), path(pgen), path(psam), path(pvar), path(prune_in)
    path keep_file
    val pc_num

    output:
    tuple val(id), path("${id}.pca.eigenvec"), path("${id}.pca.eigenval"), emit: pca
    path("${id}.pca.log"), emit: logs

    script:
    """
    set -euo pipefail
    exec > ${id}.pca.log 2>&1

    # plink2 (b.1.4 and later) refuses --pca when the retained set still holds a
    # variant below 1/(4*sqrt(n)), because the GRM becomes unstable at very low MAF.
    # On an unfiltered site set that guard always fires, and dropping those sites
    # would defeat the point of using every site. --grm-maf sets a floor for the
    # GRM / PCA weighting only, so the matrix keeps every variant while satisfying
    # the check.
    n_keep=\$(wc -l < ${keep_file})
    grm_maf=\$(awk -v n="\${n_keep}" 'BEGIN { printf "%.8f", 1 / (4 * sqrt(n)) }')
    echo "cohort \$((n_keep)) samples, --grm-maf \${grm_maf} (plink2 --pca MAF floor)"

    # --keep is the in_structure cohort, so the PCA is computed on exactly the
    # samples the figures describe.
    plink2 --pfile ${id} \\
        --extract ${prune_in} \\
        --keep ${keep_file} \\
        --grm-maf "\${grm_maf}" \\
        --pca approx ${pc_num} \\
        --allow-extra-chr \\
        --threads ${task.cpus} \\
        --out ${id}.pca

    echo "samples in PCA:\$(( \$(wc -l < ${id}.pca.eigenvec) - 1 ))"
    """
}


process prepare_popstruct_meta {
    tag "popstruct meta: ${cohort}"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/info", mode: 'copy', pattern: "*.tsv"
    publishDir "${params.output_dir}/${params.job}/stats/${params.mod}/logs", mode: 'copy', pattern: "*.log"
    // Population-structure tooling lives in its own env; see environment_popstruct.yml.
    conda "${params.user_dir}/miniconda3/envs/popstruct"
    label 'cpus_1'

    input:
    path wap_map
    path db_meta
    path bam_qc
    path flagged
    path combine_map
    path annotation_json
    val cohort
    val min_depth
    val prefix
    val panel_members_only
    val exclude_flagged

    output:
    path "${prefix}.meta.tsv", emit: meta
    path "${prefix}.cohort_flow.tsv", emit: flow
    path "${prefix}.duplicates.tsv", emit: duplicates
    path "${prefix}.log", emit: logs

    script:
    // Groovy booleans interpolate as `true`/`false`; Python needs True/False.
    def py_panel = panel_members_only ? 'True' : 'False'
    def py_flagged = exclude_flagged ? 'True' : 'False'
    """
    #!/usr/bin/env python
    import sys

    sys.stdout = open("${prefix}.log", "w")
    sys.stderr = sys.stdout
    if "${params.src_dir}" and "${params.src_dir}" != "null":
        sys.path.insert(0, "${params.src_dir}/python")

    from genetics.genomics.population.meta import build_sample_meta

    build_sample_meta(
        "${wap_map}",
        "${db_meta}",
        "${combine_map}",
        "${bam_qc}",
        "${flagged}",
        "${prefix}",
        cohort="${cohort}",
        min_depth=float("${min_depth}"),
        panel_members_only=${py_panel},
        exclude_flagged=${py_flagged},
        annotation_json="${annotation_json}",
    )
    """
}
