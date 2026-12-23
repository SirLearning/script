nextflow.enable.dsl=2

/*
 * WAP association compute on the genotype publish tree.
 *
 * Cohort contract (doc/project_knowledge/domain/sample_cohorts.yaml): only WAP
 * accessions carry phenotypes, so association runs restrict genotypes to
 * assoc.keep. Variant restriction comes from partial_task variant_sets
 * (*.extract lists), not from ad-hoc MAF filters here.
 *
 * Compute stays in native tools (plink2 / gcta). Plotting lives in gwas_plot.nf.
 */

/*
 * Structure covariates for the WAP panel.
 *
 * Population structure is a property of the individual, not of a subgenome, so
 * PCs are computed once from one pfile (params.assoc_wap_pca_source) and reused
 * for every subgenome's GLM. Per-subgenome PCA also fails outright on the
 * unanchored `Others` pfile, where almost nothing survives the MAF and LD filters.
 */
process plink2_wap_pca_covar {
    tag "wap pca: ${id}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/assoc/pca", mode: 'copy', pattern: "*.{eigenvec,eigenval}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"
    conda "${params.user_dir}/miniconda3/envs/stats"
    label 'cpus_32'

    input:
    tuple val(id), val(chr), val(prefix), path(pgen), path(psam), path(pvar)
    path keep

    output:
    path "${id}.wap.pca.eigenvec", emit: covar
    path "*.eigenval", emit: eigenval
    path "*.log", emit: logs

    script:
    """
    set -euo pipefail
    exec > ${id}.wap_pca.log 2>&1

    plink2 --pfile ${prefix} \\
        --keep ${keep} \\
        --allow-extra-chr \\
        --maf ${params.assoc_wap_pca_maf} \\
        --indep-pairwise ${params.pca_ld_window} ${params.pca_ld_step} ${params.pca_ld_r2} \\
        --threads ${task.cpus} \\
        --out ${id}.wap

    plink2 --pfile ${prefix} \\
        --keep ${keep} \\
        --allow-extra-chr \\
        --extract ${id}.wap.prune.in \\
        --pca approx ${params.pc_num} \\
        --threads ${task.cpus} \\
        --out ${id}.wap.pca
    """
}

process plink2_wap_glm {
    tag "wap glm ${trait}: ${id}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/assoc", mode: 'copy', pattern: "*.glm.*"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"
    conda "${params.user_dir}/miniconda3/envs/stats"
    label 'cpus_16'

    input:
    tuple val(id), val(chr), val(prefix), path(pgen), path(psam), path(pvar)
    path keep
    path phenotype
    val trait
    path covar
    path extract

    output:
    tuple val(id), val(trait), path("${id}.${trait}.glm.*"), emit: glm
    path "*.log", emit: logs

    script:
    def covar_arg = covar.name == 'NO_COVAR' ? '' : "--covar ${covar} --covar-variance-standardize"
    def extract_arg = extract.name == 'NO_EXTRACT' ? '' : "--extract ${extract}"
    """
    set -euo pipefail
    exec > ${id}.${trait}.wap_glm.log 2>&1

    plink2 --pfile ${prefix} \\
        --keep ${keep} \\
        --allow-extra-chr \\
        --pheno ${phenotype} \\
        --pheno-name ${trait} \\
        ${covar_arg} ${extract_arg} \\
        --glm omit-ref no-x-sex hide-covar \\
        --threads ${task.cpus} \\
        --out ${id}
    """
}

/*
 * GCTA fastGWA-mlm on the same keep, trait, and PCs as plink2_wap_glm.
 *
 * gcta64 1.94.1 rejects chromosome names (chr1A) and does not launch --mlma.
 * --fastGWA is obsolete; the association flag is --fastGWA-mlm, which needs a
 * sparse GRM (--sparse-cutoff). Chromosomes are recoded to 1..N for GCTA and
 * written back to names in the published .fastGWA so the Manhattan matches GLM.
 */
process gcta_wap_gwas {
    tag "wap gcta ${trait}: ${id}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/assoc", mode: 'copy', pattern: "*.fastGWA"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"
    conda "${params.user_dir}/miniconda3/envs/stats"
    maxForks 1
    errorStrategy 'terminate'

    input:
    tuple val(id), val(chr), val(prefix), path(pgen), path(psam), path(pvar)
    path keep
    path phenotype
    val trait
    path covar
    path extract

    output:
    tuple val(id), val(trait), path("${id}.${trait}.gcta.fastGWA"), emit: assoc
    path "*.log", emit: logs

    script:
    def extract_arg = extract.name == 'NO_EXTRACT' ? '' : "--extract ${extract}"
    def qcovar_arg = covar.name == 'NO_COVAR' ? '' : "--qcovar ${id}.qcovar"
    def cutoff = params.assoc_wap_gcta_sparse_cutoff
    """
    set -euo pipefail
    exec > ${id}.${trait}.gcta.log 2>&1

    plink2 --pfile ${prefix} \\
        --keep ${keep} \\
        --allow-extra-chr \\
        ${extract_arg} \\
        --make-bed \\
        --threads ${task.cpus} \\
        --out ${id}.raw

    awk 'BEGIN{OFS="\\t"}
        {
            if (!(\$1 in map)) { map[\$1] = ++n; print n, \$1 > "${id}.chr_map.tsv" }
            \$1 = map[\$1]
            print
        }' ${id}.raw.bim > ${id}.bim
    cp ${id}.raw.bed ${id}.bed
    cp ${id}.raw.fam ${id}.fam
    nchrom=\$(wc -l < ${id}.chr_map.tsv)

    python3 - <<'PY'
import csv
trait = "${trait}"
with open("${phenotype}", newline="") as handle, open("${id}.gcta.pheno", "w", newline="") as out:
    reader = csv.DictReader(handle, delimiter="\\t")
    fields = reader.fieldnames or []
    fid_key = next(key for key in fields if key.lstrip("#") == "FID")
    iid_key = next(key for key in fields if key.lstrip("#") == "IID")
    if trait not in fields:
        raise SystemExit(f"missing trait column {trait}")
    writer = csv.writer(out, delimiter="\\t", lineterminator="\\n")
    writer.writerow(["FID", "IID", trait])
    for row in reader:
        value = row[trait]
        if value is None or value in ("", "NA", "NaN", "nan"):
            continue
        writer.writerow([row[fid_key], row[iid_key], value])
PY

    if [ "${covar.name}" != "NO_COVAR" ]; then
        awk 'BEGIN{OFS="\\t"}
            NR==1 {
                for (i = 1; i <= NF; i++) header[\$i] = i
                fid = ("#FID" in header) ? header["#FID"] : (("FID" in header) ? header["FID"] : 0)
                iid = ("#IID" in header) ? header["#IID"] : header["IID"]
                next
            }
            {
                sample_fid = fid ? \$fid : 0
                printf "%s\\t%s", sample_fid, \$iid
                for (i = 1; i <= NF; i++) if (i != fid && i != iid) printf "\\t%s", \$i
                printf "\\n"
            }' ${covar} > ${id}.qcovar
    fi

    ${params.wheat_gcta_bin} \\
        --bfile ${id} \\
        --autosome-num \${nchrom} \\
        --make-grm \\
        --sparse-cutoff ${cutoff} \\
        --thread-num ${task.cpus} \\
        --out ${id}.sp

    ${params.wheat_gcta_bin} \\
        --bfile ${id} \\
        --autosome-num \${nchrom} \\
        --grm-sparse ${id}.sp \\
        --fastGWA-mlm \\
        --pheno ${id}.gcta.pheno \\
        --mpheno 1 \\
        ${qcovar_arg} \\
        --thread-num ${task.cpus} \\
        --out ${id}.${trait}.gcta

    awk 'BEGIN{FS=OFS="\\t"}
        NR==FNR { name[\$1] = \$2; next }
        FNR==1 { print; next }
        { if (\$1 in name) \$1 = name[\$1]; print }' \\
        ${id}.chr_map.tsv ${id}.${trait}.gcta.fastGWA > ${id}.${trait}.gcta.named
    mv ${id}.${trait}.gcta.named ${id}.${trait}.gcta.fastGWA
    """
}

/*
 * Rare-variant gene burden for one subgenome and one variant_sets set.
 *
 * plink2 has no gene-collapsing test, so the regression runs in Python. plink2
 * still does the genotype work: it applies the cohort keep and the set's extract
 * list and writes an additive matrix, which the burden module then folds into one
 * score per gene. Gene membership comes from {id}.variant_sets.tsv (VEP Gene) —
 * the *.extract list carries variant IDs only.
 */
process wap_burden_test {
    tag "wap burden ${trait}: ${id} ${set_name}"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/assoc", mode: 'copy', pattern: "*.burden.tsv"
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/logs", mode: 'copy', pattern: "*.log"
    conda "${params.user_dir}/miniconda3/envs/stats"
    label 'cpus_16'

    input:
    // pfile and set travel as one tuple: two parallel channels would be zipped by
    // arrival order, which risks pairing a subgenome with another's extract list.
    tuple val(id), val(chr), val(prefix), path(pgen), path(psam), path(pvar),
        val(set_name), path(extract), path(variant_sets)
    path keep
    path phenotype
    val trait
    path covar

    output:
    tuple val(id), val(trait), val(set_name), path("*.burden.tsv"), emit: burden
    path "*.log", emit: logs

    script:
    def covar_arg = covar.name == 'NO_COVAR' ? 'None' : "\"${covar}\""
    """
    set -euo pipefail
    exec > ${id}.${trait}.${set_name}.burden.log 2>&1

    plink2 --pfile ${prefix} \\
        --keep ${keep} \\
        --extract ${extract} \\
        --allow-extra-chr \\
        --export Av \\
        --threads ${task.cpus} \\
        --out ${id}.${set_name}

    python - <<'PY'
import sys

if "${params.src_dir}" and "${params.src_dir}" != "null":
    sys.path.insert(0, "${params.src_dir}/python")

from genetics.gwas.burden import run_burden_test

run_burden_test(
    "${id}.${set_name}.traw",
    "${variant_sets}",
    "${set_name}",
    "${phenotype}",
    "${trait}",
    "${id}.${trait}.${set_name}",
    covar_table=${covar_arg},
    collapse="${params.assoc_wap_burden_collapse}",
)
PY
    """
}
