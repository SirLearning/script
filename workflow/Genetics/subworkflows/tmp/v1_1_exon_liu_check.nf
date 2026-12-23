#!/usr/bin/env nextflow
// Independently reconstruct one observed nonconverged chrUn gene/trait test.
nextflow.enable.dsl=2

process check_liu {
    conda "${params.user_dir}/miniconda3/envs/stats_r"
    cpus 1
    memory '8 GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/supplement/chrUn/pilot_liu", mode: 'copy', overwrite: false, pattern: 'liu.direct.audit.tsv'
    input:
    path bed
    path bim
    path fam
    path sets
    path wap
    path pheno
    path pca
    path gene_model
    output:
    path 'liu.direct.audit.tsv'
    script:
    """
    set -euo pipefail
    export R_LIBS_USER=${params.home_dir}/20stats.genome/26run_v1_1_exon_skat_setup/Rlib
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    Rscript - <<'RS'
    library(data.table)
    library(BEDMatrix)
    source('${gene_model}')
    fam <- fread('${fam}', header=FALSE)
    bim <- fread('${bim}', header=FALSE)
    set <- fread('${sets}')
    counts <- fread('${wap}')
    ids <- as.character(fam\$V2)
    set <- set[Gene=='TraesCSU02G000400' & as.character(set_plof_rare_wap) %in% c('True','TRUE','1')]
    ci <- match(set\$ID, counts\$ID)
    stopifnot(!anyNA(ci))
    minor <- pmin(counts\$ALT_CTS[ci], counts\$OBS_CT[ci]-counts\$ALT_CTS[ci])
    set <- set[counts\$OBS_CT[ci] > 0 & minor > 0 & 100*minor < counts\$OBS_CT[ci]]
    ci <- match(set\$ID, counts\$ID)
    bi <- match(set\$ID, bim\$V2)
    stopifnot(length(bi)==2L, !anyNA(bi), all(bim\$V5[bi] == counts\$ALT[ci]))
    z <- BEDMatrix('${bed}', n=nrow(fam), p=nrow(bim))[, bi, drop=FALSE]
    rownames(z) <- ids
    flip <- 2*counts\$ALT_CTS[ci] > counts\$OBS_CT[ci]
    if (any(flip)) z[,flip] <- 2-z[,flip,drop=FALSE]
    pheno <- fread('${pheno}', na.strings='NA')
    pcs <- fread('${pca}')
    pc_cols <- paste0('PC', 1:10)
    y <- pheno\$GW_M_g1000grn_mean[match(ids, pheno\$IID)]
    x <- as.matrix(pcs[match(ids, pcs[['#IID']]), ..pc_cols])
    obj <- prepare_gene_null(y, x, ids)
    observed <- gene_association(z, y, x, obj, ids)
    stopifnot(identical(observed\$status, 'skat_liu_fallback'), observed\$n_variants_tested==2L)
    zz <- z[obj\$complete,,drop=FALSE]
    for (j in seq_len(ncol(zz))) zz[is.na(zz[,j]),j] <- mean(zz[,j],na.rm=TRUE)
    null_data <- data.frame(y=obj\$y, obj\$design[,-1,drop=FALSE])
    independent_null <- SKAT::SKAT_Null_Model(y ~ ., data=null_data, out_type='C')
    direct <- SKAT::SKAT(zz, independent_null, kernel='linear.weighted', method='liu.mod',
                         weights.beta=c(1,25), impute.method='fixed', is_dosage=TRUE,
                         missing_cutoff=1, max_maf=1)
    stopifnot(direct\$param\$n.marker.test==2L,
              isTRUE(all.equal(observed\$skat_p, direct\$p.value, tolerance=1e-12)))
    fwrite(data.frame(gene='TraesCSU02G000400', trait='GW_M_g1000grn_mean', samples=observed\$n_samples,
                      variants=2, observed=observed\$skat_p, direct=direct\$p.value), 'liu.direct.audit.tsv', sep='\\t')
    RS
    """
}

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    def root = "${params.output_dir}/${params.job}"
    def base = "${root}/process/${params.mod}"
    def prefix = "${base}/analysis_input/Others.analysis"
    check_liu(file("${prefix}.bed",checkIfExists:true), file("${prefix}.bim",checkIfExists:true), file("${prefix}.fam",checkIfExists:true),
              file("${root}/stats/${params.mod}/info/Others_chrUn.variant_sets.tsv",checkIfExists:true), file("${base}/variant/Others.assoc.acount",checkIfExists:true),
              file("${base}/sample/wap_v2.pheno.tsv",checkIfExists:true), file("${base}/assoc/pca/A.wap.pca.eigenvec",checkIfExists:true),
              file("${params.src_dir}/r/genetics/static/gene_association.R",checkIfExists:true))
}
