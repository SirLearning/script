#!/usr/bin/env nextflow
// Verify BEDMatrix A1 dosages against PLINK's additive export.
nextflow.enable.dsl=2

process reader_check {
    conda "${params.user_dir}/miniconda3/envs/stats_r"
    cpus 2
    memory '8 GB'
    errorStrategy 'terminate'
    publishDir "${params.output_dir}/${params.job}/process/${params.mod}/analysis_input", mode: 'copy', overwrite: false, pattern: '*.reader_flip.audit.tsv'
    input:
    tuple val(sg), path(bed), path(bim), path(fam), path(acount)
    output:
    path "${sg}.reader_flip.audit.tsv"
    script:
    """
    set -euo pipefail
    awk 'FNR==NR {n++; next} (FNR-1) % int((n+49)/50) == 0 {print \$2, \$5}' ${bim} ${bim} > selected.alleles
    awk 'FNR>1 && \$6>0 && 2*\$5>\$6 {print \$2; if (++n==10) exit}' ${acount} > alt_major.ids
    awk 'FNR==NR {seen[\$1]=1; next} FILENAME==ARGV[2] {wanted[\$1]=1; next} (\$2 in wanted) && !(\$2 in seen) {print \$2, \$5}' selected.alleles alt_major.ids ${bim} >> selected.alleles
    awk '{print \$1}' selected.alleles > selected.ids
    awk 'FNR==NR {wanted[\$1]=1; next} FNR>1 && (\$2 in wanted) {if (\$6>0 && 2*\$5>\$6) print \$2, \$3; else print \$2, \$4}' selected.ids ${acount} > selected.minor.alleles
    ${params.user_dir}/miniconda3/envs/stats/bin/plink2 --bfile ${sg}.analysis \\
        --allow-extra-chr --extract selected.ids --export A --export-allele selected.alleles --threads ${task.cpus} --out exported
    ${params.user_dir}/miniconda3/envs/stats/bin/plink2 --bfile ${sg}.analysis \\
        --allow-extra-chr --extract selected.ids --export A --export-allele selected.minor.alleles --threads ${task.cpus} --out minor
    export R_LIBS_USER=${params.home_dir}/20stats.genome/26run_v1_1_exon_skat_setup/Rlib
    Rscript - <<'RS'
    library(BEDMatrix)
    library(data.table)
    bim <- fread('${bim}', header=FALSE)
    fam <- fread('${fam}', header=FALSE)
    raw <- fread('exported.raw')
    selected <- fread('selected.alleles', header=FALSE)
    indices <- match(selected\$V1, bim\$V2)
    stopifnot(!anyNA(indices), !anyDuplicated(indices), all(selected\$V2 == bim\$V5[indices]))
    n <- length(indices)
    stopifnot(identical(as.character(raw\$IID), as.character(fam\$V2)))
    columns <- paste0(bim\$V2[indices], '_', bim\$V5[indices])
    stopifnot(all(columns %in% names(raw)))
    from_bed <- BEDMatrix('${bed}', simple_names=TRUE)[, indices, drop=FALSE]
    from_raw <- as.matrix(raw[, ..columns])
    stopifnot(identical(dim(from_bed), dim(from_raw)))
    stopifnot(isTRUE(all.equal(unname(from_bed), unname(from_raw), check.attributes=FALSE)))
    minor_alleles <- fread('selected.minor.alleles', header=FALSE)
    minor_i <- match(selected\$V1, minor_alleles\$V1)
    stopifnot(!anyNA(minor_i), nrow(minor_alleles)==n)
    chosen <- minor_alleles\$V2[minor_i]
    flip <- chosen != selected\$V2
    stopifnot(any(flip))
    oriented <- from_bed
    if (any(flip)) oriented[, flip] <- 2-oriented[, flip, drop=FALSE]
    minor <- fread('minor.raw')
    stopifnot(identical(as.character(minor\$IID), as.character(fam\$V2)))
    minor_columns <- paste0(selected\$V1, '_', chosen)
    stopifnot(all(minor_columns %in% names(minor)))
    stopifnot(isTRUE(all.equal(unname(oriented), unname(as.matrix(minor[, ..minor_columns])), check.attributes=FALSE)))
    fwrite(data.frame(subgenome='${sg}', samples=nrow(raw), variants=n, flipped=sum(flip), differences=0), '${sg}.reader_flip.audit.tsv', sep='\\t')
    RS
    """
}

workflow {
    if (params.job != 'test_plink' || params.mod != 'v1_1_exon') error 'Expected test_plink/v1_1_exon'
    def selected = params.analysis_subgenomes ? "${params.analysis_subgenomes}".split(',').collect { it.trim() } : ['A','B','D']
    if (!selected || selected.any { !(it in ['A','B','D','Others']) } || selected.toSet().size() != selected.size()) error 'Invalid analysis_subgenomes'
    def base = "${params.output_dir}/${params.job}/process/${params.mod}"
    def jobs = selected.collect { sg ->
        def prefix = "${base}/analysis_input/${sg}.analysis"
        tuple(sg, file("${prefix}.bed",checkIfExists:true), file("${prefix}.bim",checkIfExists:true), file("${prefix}.fam",checkIfExists:true), file("${base}/variant/${sg}.assoc.acount",checkIfExists:true))
    }
    reader_check(channel.fromList(jobs))
}
