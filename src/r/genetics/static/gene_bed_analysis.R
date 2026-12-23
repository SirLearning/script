# Memory-mapped gene analysis. Source gene_association.R before calling this function.

partition_gene_ids <- function(genes, shard_index=0L, shard_count=1L) {
    if (length(shard_index) != 1L || length(shard_count) != 1L ||
        !is.finite(shard_index) || !is.finite(shard_count) ||
        shard_index != as.integer(shard_index) || shard_count != as.integer(shard_count) ||
        shard_count < 1L || shard_index < 0L || shard_index >= shard_count ||
        anyNA(genes) || anyDuplicated(genes)) stop('Invalid gene shard specification')
    genes <- sort(as.character(genes))
    genes[(seq_along(genes)-1L) %% shard_count == shard_index]
}

run_gene_bed <- function(bed_prefix, sets_path, wap_counts_path, wgs_counts_path, phenotype_path, pca_path,
                         output_path, audit_path, max_genes=Inf, traits=NULL, shard_index=0L, shard_count=1L,
                         expected_path=NULL, exclude_path=NULL) {
    requireNamespace('data.table')
    requireNamespace('BEDMatrix')
    requireNamespace('digest')
    data.table::setDTthreads(1L)
    dt <- data.table::fread
    bim <- dt(paste0(bed_prefix, '.bim'), header=FALSE)
    fam <- dt(paste0(bed_prefix, '.fam'), header=FALSE)
    ids <- as.character(fam$V2)
    if (anyNA(ids) || anyDuplicated(ids) || anyDuplicated(bim$V2)) stop('Duplicate genotype sample or variant IDs')
    sets <- dt(sets_path, select=c('ID','Gene','coding_mask','set_plof_rare_wap','set_protein_altering_rare_both'))
    af <- dt(wap_counts_path, select=c('ID','REF','ALT','ALT_CTS','OBS_CT'))
    wgs <- dt(wgs_counts_path, select=c('ID','REF','ALT','ALT_CTS','OBS_CT'))
    # A variant ID may be reused across genes; each (ID, Gene) pair is unique.
    if (anyDuplicated(sets[, c('ID','Gene'), with=FALSE]) ||
        anyDuplicated(af$ID) || anyDuplicated(wgs$ID)) stop('Duplicate set (ID, Gene) pairs or frequency variant IDs')
    masks <- c('plof_rare_wap','protein_altering_rare_both')
    for (name in masks) {
        col <- paste0('set_', name)
        sets[[col]] <- as.character(sets[[col]]) %in% c('True','TRUE','1')
    }
    selected <- sets[sets$coding_mask %in% c('plof_high','mis_consensus','mis_severe','protein_altering'), ]
    bi <- match(selected$ID, bim$V2)
    fi <- match(selected$ID, af$ID)
    wi <- match(selected$ID, wgs$ID)
    if (anyNA(bi) || anyNA(fi) || anyNA(wi)) stop('Selected variants missing from BED or frequency table')
    ref <- as.character(af$REF[fi]); alt <- as.character(af$ALT[fi])
    a1 <- as.character(bim$V5[bi]); a2 <- as.character(bim$V6[bi])
    if (any(!((a1 == ref & a2 == alt) | (a1 == alt & a2 == ref)))) stop('BED and AF allele mismatch')
    if (any(ref != as.character(wgs$REF[wi]) | alt != as.character(wgs$ALT[wi]))) stop('WAP and WGS allele mismatch')
    ac <- as.numeric(af$ALT_CTS[fi]); an <- as.numeric(af$OBS_CT[fi])
    wc <- as.numeric(wgs$ALT_CTS[wi]); wn <- as.numeric(wgs$OBS_CT[wi])
    if (any(!is.finite(ac) | !is.finite(an) | !is.finite(wc) | !is.finite(wn)) ||
        any(ac < 0 | ac > an | wc < 0 | wc > wn)) stop('Invalid allele counts')
    wap_minor <- pmin(ac, an-ac); wgs_minor <- pmin(wc, wn-wc)
    wap_rare <- an > 0 & wap_minor > 0 & 100*wap_minor < an
    wgs_rare <- wn > 0 & 100*wgs_minor < wn
    exact_plof <- selected$coding_mask == 'plof_high' & wap_rare
    exact_protein <- wap_rare & wgs_rare
    previous_plof <- selected$set_plof_rare_wap
    previous_protein <- selected$set_protein_altering_rare_both
    selected$set_plof_rare_wap <- exact_plof
    selected$set_protein_altering_rare_both <- exact_protein
    no_gene <- is.na(selected$Gene) | selected$Gene %in% c('', '-', '.')
    excluded_ids <- if (is.null(exclude_path)) character() else unique(as.character(dt(exclude_path, select='ID')$ID))
    excluded <- selected$ID %in% excluded_ids
    eligible <- (exact_plof | exact_protein) & !no_gene & !excluded
    audit <- data.frame(selected=nrow(selected), missing_gene=sum(no_gene),
                        missing_wap=sum(an == 0), missing_wgs=sum(wn == 0),
                        monomorphic_wap=sum(an > 0 & wap_minor == 0),
                        maf_at_least_1pct=sum(an > 0 & 100*wap_minor >= an),
                        prior_plof_disagreements=sum(previous_plof != exact_plof),
                        prior_protein_disagreements=sum(previous_protein != exact_protein),
                        ambiguous_coding_candidates=sum(excluded),
                        ambiguous_plof_removed=sum(exact_plof & !no_gene & excluded),
                        ambiguous_protein_removed=sum(exact_protein & !no_gene & excluded),
                        plof_eligible=sum(exact_plof & !no_gene & !excluded),
                        protein_eligible=sum(exact_protein & !no_gene & !excluded), eligible=sum(eligible))
    selected <- selected[eligible, ]
    selected$bed_index <- bi[eligible]
    selected$chrom <- as.character(bim$V1[bi[eligible]])
    selected$position <- as.integer(bim$V4[bi[eligible]])
    selected$flip <- (a1[eligible] == alt[eligible] & 2*ac[eligible] > an[eligible]) |
                     (a1[eligible] == ref[eligible] & 2*ac[eligible] < an[eligible])
    if (!nrow(selected)) stop('No eligible polymorphic rare variants')
    pheno <- dt(phenotype_path, na.strings=c('NA',''))
    pcs <- dt(pca_path)
    pc_names <- paste0('PC', seq_len(10))
    if (!all(c('IID') %in% names(pheno)) || !all(c('#IID',pc_names) %in% names(pcs))) stop('Missing phenotype or PC columns')
    if (anyDuplicated(pheno$IID) || anyDuplicated(pcs[['#IID']])) stop('Duplicate phenotype or PC sample IDs')
    pi <- match(ids, pheno$IID); ci <- match(ids, pcs[['#IID']])
    if (anyNA(ci) || nrow(pcs) != length(ids)) stop('PC IDs do not exactly match BED samples')
    x <- as.matrix(pcs[ci, ..pc_names]); storage.mode(x) <- 'double'
    if (any(!is.finite(x))) stop('Nonfinite PC values')
    if (is.null(traits)) traits <- setdiff(names(pheno), 'IID')
    if (!length(traits) || any(!traits %in% names(pheno))) stop('Missing requested trait columns')
    nulls <- lapply(traits, function(trait) {
        y <- as.numeric(pheno[[trait]][pi])
        tryCatch(prepare_gene_null(y, x, ids), error=function(e) conditionMessage(e))
    })
    names(nulls) <- traits
    matrix <- BEDMatrix::BEDMatrix(paste0(bed_prefix,'.bed'), n=nrow(fam), p=nrow(bim))
    groups <- split(seq_len(nrow(selected)), selected$Gene)
    genes <- partition_gene_ids(names(groups), shard_index, shard_count)
    audit$total_genes <- length(groups)
    audit$shard_index <- shard_index
    audit$shard_count <- shard_count
    audit$shard_genes <- length(genes)
    if (is.finite(max_genes)) genes <- head(genes, as.integer(max_genes))
    if (!length(genes)) stop('No genes available for analysis')
    member <- selected[selected$Gene %in% genes, ]
    lines <- c(paste(member$Gene[member$set_plof_rare_wap], 'plof_rare_wap', member$ID[member$set_plof_rare_wap], sep='\t'),
               paste(member$Gene[member$set_protein_altering_rare_both], 'protein_altering_rare_both', member$ID[member$set_protein_altering_rare_both], sep='\t'))
    audit$membership_rows <- length(lines)
    audit$membership_sha256 <- digest::digest(paste(sort(lines, method='radix'),collapse='\n'),algo='sha256',serialize=FALSE)
    if (file.exists(output_path) || file.exists(audit_path) || (!is.null(expected_path) && file.exists(expected_path))) stop('Refusing to overwrite analysis output')
    data.table::fwrite(audit, audit_path, sep='\t')
    if (!is.null(expected_path)) {
        expected <- data.table::rbindlist(lapply(genes, function(gene) {
            rows <- groups[[gene]]
            present <- masks[vapply(masks, function(mask) any(selected[[paste0('set_', mask)]][rows]), logical(1))]
            data.frame(gene=gene, mask=present)
        }))
        data.table::fwrite(expected, expected_path, sep='\t')
    }
    first <- TRUE
    tested <- finite_burden <- finite_skat <- 0L
    blank <- list(n_samples=NA_integer_, n_variants_input=NA_integer_, n_variants_tested=NA_integer_,
                  n_missing=NA_integer_, n_carriers=NA_integer_, burden_beta=NA_real_, burden_p=NA_real_,
                  burden_zero_beta=NA_real_, burden_zero_p=NA_real_, skat_p=NA_real_, skat_reported_davies_p=NA_real_,
                  skat_liu_p=NA_real_, skat_converged=NA, skat_method='', skat_warning='',
                  status='', error='')
    for (gene in genes) {
        rows <- groups[[gene]]
        if (length(unique(selected$chrom[rows])) != 1L) stop('Gene maps to multiple reference chromosomes')
        z <- matrix[, selected$bed_index[rows], drop=FALSE]
        rownames(z) <- ids
        flips <- selected$flip[rows]
        if (any(flips)) z[, flips] <- 2-z[, flips, drop=FALSE]
        out <- list()
        for (mask in masks) {
            use <- selected[[paste0('set_',mask)]][rows]
            if (!any(use)) next
            for (trait in traits) {
                null <- nulls[[trait]]
                if (is.character(null)) {
                    value <- list(status='null_invalid', error=null)
                } else {
                    value <- tryCatch(gene_association(z[, use, drop=FALSE], null$trait, x, null, ids),
                                      error=function(e) list(status='test_error', error=conditionMessage(e)))
                }
                value <- utils::modifyList(blank, value)
                tested <- tested + 1L
                finite_burden <- finite_burden + as.integer(is.finite(value$burden_p))
                finite_skat <- finite_skat + as.integer(is.finite(value$skat_p))
                out[[length(out)+1L]] <- c(list(gene=gene, chrom=selected$chrom[rows[1]],
                                                position=min(selected$position[rows[use]]),
                                                mask=mask, trait=trait), value)
            }
        }
        if (length(out)) {
            table <- data.table::rbindlist(out, fill=TRUE)
            data.table::fwrite(table, output_path, sep='\t', append=!first, col.names=first, na='NA')
            first <- FALSE
        }
    }
    if (first) stop('No gene tests were written')
    if (!tested || !finite_burden || !finite_skat) stop('No finite burden or SKAT p-values were produced')
    invisible(audit)
}
