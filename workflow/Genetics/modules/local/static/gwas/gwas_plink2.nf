nextflow.enable.dsl=2

process plink2_gwas_glm {
    tag "plink2 glm: ${id}"
    label 'cpus_8'
    conda "${params.user_dir}/miniconda3/envs/stats"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/compute", mode: 'copy', pattern: "*.{glm.linear,log}"

    input:
    tuple val(id), val(chr), val(prefix), path(pgen), path(psam), path(pvar)
    path phenotype
    val trait

    output:
    path "${id}.gwas.glm.linear", emit: glm
    val 'plink2', emit: source

    script:
    """
    set -euo pipefail
    exec > ${id}.plink2_glm.log 2>&1
    python3 -c "from genetics.genomics.plink.results_io import prepare_plink_phenotype_table; prepare_plink_phenotype_table('${phenotype}', '${trait}', '${id}.pheno.tsv')"
    plink2 --pfile ${prefix} \\
        --allow-extra-chr \\
        --pheno ${id}.pheno.tsv \\
        --pheno-name ${trait} \\
        --glm omit-ref no-x-sex hide-covar \\
        --threads ${task.cpus} \\
        --out ${id}.gwas
    """
}

process gcta_gwas {
    tag "gcta grm pca: ${id}"
    label 'cpus_8'
    conda "${params.user_dir}/miniconda3/envs/stats"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/compute", mode: 'copy', pattern: "*.{grm.bin,grm.N.bin,grm.id,eigenvec,eigenval,log}"

    input:
    tuple val(id), val(chr), val(prefix), path(pgen), path(psam), path(pvar)

    output:
    path "${id}.grm.bin", emit: grm
    path "${id}.grm.N.bin", emit: grm_n
    path "${id}.grm.id", emit: grm_id
    path "${id}.pca.eigenvec", emit: eigenvec
    path "${id}.pca.eigenval", emit: eigenval

    script:
    // Song Xu WEGA (GCTA 1.94.1): --bfile --make-grm, then --grm --pca 3.
    // --thread-num is the speedup named in that PCA log. This build does not
    // launch --mlma, and --fastGWA is obsolete (--fastGWA-mlm needs a sparse GRM).
    def n_pcs = params.wheat_gcta_n_pcs
    """
    set -euo pipefail
    exec > ${id}.gcta.log 2>&1
    plink2 --pfile ${prefix} --allow-extra-chr --make-bed --threads ${task.cpus} --out ${id}
    ${params.wheat_gcta_bin} \\
        --bfile ${id} \\
        --make-grm \\
        --thread-num ${task.cpus} \\
        --out ${id}
    ${params.wheat_gcta_bin} \\
        --grm ${id} \\
        --pca ${n_pcs} \\
        --thread-num ${task.cpus} \\
        --out ${id}.pca
    """
}
