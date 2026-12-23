# LMM gene shard runner.  This is the new LMM analogue of the 52run
# gene_bed_analysis.R driver.  Variant selection, allele checks, exclusion and
# mask construction are intentionally kept identical to 52run; only the null
# model and the per-gene/per-trait test calculation change.
#
# The null RDS is the only shared LMM object.  It contains one REML null per
# trait and one restricted eigenbasis per distinct trait complete-case sample
# set, so panels and masks are all evaluated against the same K/null.

lmm_partition_gene_ids <- function(genes, shard_index = 0L, shard_count = 1L) {
    if (length(shard_index) != 1L || length(shard_count) != 1L ||
        !is.finite(shard_index) || !is.finite(shard_count) ||
        shard_index != as.integer(shard_index) ||
        shard_count != as.integer(shard_count) ||
        shard_count < 1L || shard_index < 0L || shard_index >= shard_count ||
        anyNA(genes) || anyDuplicated(genes)) {
        stop('Invalid gene shard specification')
    }
    genes <- sort(as.character(genes))
    genes[(seq_along(genes) - 1L) %% shard_count == shard_index]
}

lmm_select_variants <- function(sets, af, wgs, bim, exclude_ids = character()) {
    sets <- data.table::as.data.table(sets)
    af <- data.table::as.data.table(af)
    wgs <- data.table::as.data.table(wgs)
    bim <- data.table::as.data.table(bim)
    if (ncol(bim) < 6L) stop('Invalid BED bim file')
    # A variant ID may be reused across genes; each (ID, Gene) pair is unique.
    if (anyDuplicated(sets[, c('ID', 'Gene'), with = FALSE]) ||
        anyDuplicated(af$ID) || anyDuplicated(wgs$ID) ||
        anyDuplicated(bim$V2)) {
        stop('Duplicate set (ID, Gene) pairs, frequency, or BED variant IDs')
    }
    masks <- c('plof_rare_wap', 'protein_altering_rare_both')
    for (name in masks) {
        col <- paste0('set_', name)
        sets[[col]] <- as.character(sets[[col]]) %in% c('True', 'TRUE', '1')
    }
    selected <- sets[sets$coding_mask %in%
                         c('plof_high', 'mis_consensus', 'mis_severe','protein_altering'), ]
    bi <- match(selected$ID, bim$V2)
    fi <- match(selected$ID, af$ID)
    wi <- match(selected$ID, wgs$ID)
    if (anyNA(bi) || anyNA(fi) || anyNA(wi)) {
        stop('Selected variants missing from BED or frequency table')
    }
    ref <- as.character(af$REF[fi])
    alt <- as.character(af$ALT[fi])
    a1 <- as.character(bim$V5[bi])
    a2 <- as.character(bim$V6[bi])
    if (any(!((a1 == ref & a2 == alt) | (a1 == alt & a2 == ref)))) {
        stop('BED and AF allele mismatch')
    }
    if (any(ref != as.character(wgs$REF[wi]) |
                alt != as.character(wgs$ALT[wi]))) {
        stop('WAP and WGS allele mismatch')
    }
    ac <- as.numeric(af$ALT_CTS[fi])
    an <- as.numeric(af$OBS_CT[fi])
    wc <- as.numeric(wgs$ALT_CTS[wi])
    wn <- as.numeric(wgs$OBS_CT[wi])
    if (any(!is.finite(ac) | !is.finite(an) | !is.finite(wc) | !is.finite(wn)) ||
        any(ac < 0 | ac > an | wc < 0 | wc > wn)) {
        stop('Invalid allele counts')
    }
    wap_minor <- pmin(ac, an - ac)
    wgs_minor <- pmin(wc, wn - wc)
    wap_rare <- an > 0 & wap_minor > 0 & 100 * wap_minor < an
    # Keep the 52run rule verbatim: WGS minor zero with wn > 0 still passes
    # this inequality; the WAP rule separately requires a polymorphic WAP site.
    wgs_rare <- wn > 0 & 100 * wgs_minor < wn
    exact_plof <- selected$coding_mask == 'plof_high' & wap_rare
    exact_protein <- wap_rare & wgs_rare
    previous_plof <- selected$set_plof_rare_wap
    previous_protein <- selected$set_protein_altering_rare_both
    selected$set_plof_rare_wap <- exact_plof
    selected$set_protein_altering_rare_both <- exact_protein
    no_gene <- is.na(selected$Gene) | selected$Gene %in% c('', '-', '.')
    excluded_ids <- unique(as.character(exclude_ids))
    excluded <- selected$ID %in% excluded_ids
    eligible <- (exact_plof | exact_protein) & !no_gene & !excluded
    audit <- data.frame(
        selected = nrow(selected),
        missing_gene = sum(no_gene),
        missing_wap = sum(an == 0),
        missing_wgs = sum(wn == 0),
        monomorphic_wap = sum(an > 0 & wap_minor == 0),
        maf_at_least_1pct = sum(an > 0 & 100 * wap_minor >= an),
        prior_plof_disagreements = sum(previous_plof != exact_plof),
        prior_protein_disagreements = sum(previous_protein != exact_protein),
        ambiguous_coding_candidates = sum(excluded),
        ambiguous_plof_removed = sum(exact_plof & !no_gene & excluded),
        ambiguous_protein_removed = sum(exact_protein & !no_gene & excluded),
        plof_eligible = sum(exact_plof & !no_gene & !excluded),
        protein_eligible = sum(exact_protein & !no_gene & !excluded),
        eligible = sum(eligible)
    )
    selected <- selected[eligible, ]
    selected$bed_index <- bi[eligible]
    selected$chrom <- as.character(bim$V1[bi[eligible]])
    selected$position <- as.integer(bim$V4[bi[eligible]])
    selected$flip <- (a1[eligible] == alt[eligible] &
                          2 * ac[eligible] > an[eligible]) |
        (a1[eligible] == ref[eligible] &
             2 * ac[eligible] < an[eligible])
    if (!nrow(selected)) stop('No eligible polymorphic rare variants')
    list(selected = selected, audit = audit, masks = masks)
}

run_lmm_bed <- function(bed_path, bim_path, fam_path, sets_path,
                        wap_counts_path, wgs_counts_path,
                        phenotype_path, pca_path, null_rds_path,
                        output_path, audit_path, exclude_path = NULL,
                        exclude_sha = NULL, panel = '', shard_index = 0L,
                        shard_count = 1L, max_genes = Inf, traits = NULL) {
    if (!requireNamespace('data.table', quietly = TRUE) ||
        !requireNamespace('BEDMatrix', quietly = TRUE) ||
        !requireNamespace('digest', quietly = TRUE) ||
        !requireNamespace('SKAT', quietly = TRUE)) {
        stop('data.table, BEDMatrix, digest and SKAT are required')
    }
    data.table::setDTthreads(1L)
    if (file.exists(output_path) || file.exists(audit_path)) {
        stop('Refusing to overwrite LMM shard output')
    }
    dt <- data.table::fread
    bim <- dt(bim_path, header = FALSE)
    fam <- dt(fam_path, header = FALSE)
    if (ncol(fam) < 2L || ncol(bim) < 6L) stop('Invalid BED metadata')
    ids <- as.character(fam$V2)
    if (anyNA(ids) || anyDuplicated(ids) || anyDuplicated(bim$V2)) {
        stop('Duplicate genotype sample or variant IDs')
    }
    if (!is.null(exclude_path)) {
        if (!file.exists(exclude_path)) stop('Exclusion file does not exist')
        if (!is.null(exclude_sha) && nzchar(as.character(exclude_sha))) {
            actual <- lmm_sha256_file(exclude_path)
            if (!identical(tolower(actual), tolower(as.character(exclude_sha)))) {
                stop('Exclusion file sha256 does not match the expected value')
            }
        }
        excluded_ids <- unique(as.character(dt(exclude_path, select = 'ID')$ID))
    } else {
        excluded_ids <- character(0)
    }

    sets <- dt(sets_path, select = c('ID', 'Gene', 'coding_mask',
                                     'set_plof_rare_wap',
                                     'set_protein_altering_rare_both'))
    af <- dt(wap_counts_path, select = c('ID', 'REF', 'ALT', 'ALT_CTS', 'OBS_CT'))
    wgs <- dt(wgs_counts_path, select = c('ID', 'REF', 'ALT', 'ALT_CTS', 'OBS_CT'))
    if (anyDuplicated(sets[, c('ID', 'Gene'), with = FALSE]) ||
        anyDuplicated(af$ID) || anyDuplicated(wgs$ID)) {
        stop('Duplicate set (ID, Gene) pairs or frequency variant IDs')
    }
    selection <- lmm_select_variants(sets, af, wgs, bim, excluded_ids)
    selected <- selection$selected
    masks <- selection$masks
    audit <- selection$audit

    null <- readRDS(null_rds_path)
    if (!is.list(null) || !identical(null$version, 1L)) {
        stop('Unsupported or missing LMM null RDS')
    }
    if (!identical(as.character(null$all_ids), ids)) {
        stop('Null sample IDs do not exactly match BED fam samples in order')
    }
    input <- lmm_read_pheno_pcs(ids, phenotype_path, pca_path)
    if (!identical(input$traits, null$traits)) {
        stop('Phenotype trait order does not match the LMM null')
    }
    trait_order <- if (is.null(traits)) {
        null$traits
    } else {
        requested <- as.character(traits)
        if (!length(requested) || anyNA(requested) || anyDuplicated(requested) ||
            any(!requested %in% null$traits)) {
            stop('Requested traits must be a non-empty unique subset of the LMM null traits')
        }
        requested
    }
    trait_ss <- integer(length(trait_order))
    names(trait_ss) <- trait_order
    for (trait in trait_order) {
        y <- as.numeric(input$pheno[[trait]][input$pi])
        complete <- is.finite(y) & rowSums(!is.finite(input$x)) == 0L
        fit <- null$trait_fits[[trait]]
        if (is.null(fit) || is.null(fit$sample_set)) {
            stop('Null RDS has no fit for trait ', trait)
        }
        ss <- fit$sample_set
        if (!identical(ids[complete], null$sample_sets[[ss]]$sample_ids)) {
            stop('Trait complete-case sample set does not match the LMM null: ', trait)
        }
        trait_ss[[trait]] <- ss
    }
    sample_sets_used <- sort(unique(as.integer(trait_ss)))
    sample_sets_used <- sample_sets_used[!is.na(sample_sets_used)]
    trait_sample_indices <- lapply(sample_sets_used, function(ss) {
        match(null$sample_sets[[ss]]$sample_ids, ids)
    })
    names(trait_sample_indices) <- as.character(sample_sets_used)
    if (any(vapply(trait_sample_indices, anyNA, logical(1)))) {
        stop('Null sample IDs are not all present in the BED fam')
    }

    groups <- split(seq_len(nrow(selected)), selected$Gene)
    genes <- lmm_partition_gene_ids(names(groups), shard_index, shard_count)
    audit$panel <- as.character(panel)
    audit$total_genes <- length(groups)
    audit$shard_index <- as.integer(shard_index)
    audit$shard_count <- as.integer(shard_count)
    audit$shard_genes <- length(genes)
    if (is.finite(max_genes)) genes <- head(genes, as.integer(max_genes))
    if (!length(genes)) stop('No genes available for analysis')
    member <- selected[selected$Gene %in% genes, ]
    lines <- c(
        paste(member$Gene[member$set_plof_rare_wap], 'plof_rare_wap',
              member$ID[member$set_plof_rare_wap], sep = '\t'),
        paste(member$Gene[member$set_protein_altering_rare_both],
              'protein_altering_rare_both',
              member$ID[member$set_protein_altering_rare_both], sep = '\t')
    )
    audit$membership_rows <- length(lines)
    audit$membership_sha256 <- digest::digest(
        paste(sort(lines, method = 'radix'), collapse = '\n'),
        algo = 'sha256', serialize = FALSE)
    audit$n_traits <- length(trait_order)
    audit$n_sample_sets <- length(sample_sets_used)
    audit$exclude_sha256 <- if (is.null(exclude_path)) NA_character_ else
        lmm_sha256_file(exclude_path)

    bed <- BEDMatrix::BEDMatrix(bed_path, n = length(ids), p = nrow(bim))
    if (!identical(as.integer(dim(bed)), c(length(ids), nrow(bim)))) {
        stop('BED dimensions do not match fam/bim')
    }

    required_columns <- c(
        'gene', 'chrom', 'position', 'mask', 'trait', 'n_samples',
        'n_variants_input', 'n_variants_tested', 'n_missing', 'n_carriers',
        'burden_beta', 'burden_p', 'skat_p', 'skat_method', 'status'
    )
    first <- TRUE
    tested_rows <- 0L
    finite_burden <- 0L
    finite_skat <- 0L
    status_counts <- integer(0)

    for (gene in genes) {
        rows <- groups[[gene]]
        if (length(unique(selected$chrom[rows])) != 1L) {
            stop('Gene maps to multiple reference chromosomes: ', gene)
        }
        z <- bed[, selected$bed_index[rows], drop = FALSE]
        rownames(z) <- ids
        flips <- selected$flip[rows]
        if (any(flips)) z[, flips] <- 2 - z[, flips, drop = FALSE]
        out <- list()
        for (mask in masks) {
            use <- selected[[paste0('set_', mask)]][rows]
            if (!any(use)) next
            z_mask <- z[, use, drop = FALSE]
            position <- min(selected$position[rows[use]])
            chrom <- selected$chrom[rows[1L]]
            # Prepare the projection once per (gene, mask, unique complete-case
            # sample set).  Traits sharing a sample set reuse the same B and
            # B_weighted; the per-trait loop below must not recompute U'Z.
            prep <- vector('list', length(sample_sets_used))
            names(prep) <- as.character(sample_sets_used)
            for (ss in sample_sets_used) {
                idx <- trait_sample_indices[[as.character(ss)]]
                z_ss <- z_mask[idx, , drop = FALSE]
                prep[[as.character(ss)]] <- lmm_prepare_mask(
                    z_ss, null$sample_sets[[ss]]$U)
            }
            for (trait in trait_order) {
                fit <- null$trait_fits[[trait]]
                ss <- trait_ss[[trait]]
                pr <- prep[[as.character(ss)]]
                if (pr$n_variants_tested == 0L) {
                    value <- list(
                        burden_beta = NA_real_, burden_p = NA_real_,
                        skat_p = NA_real_, skat_method = '',
                        status = 'no_polymorphic_variants'
                    )
                } else {
                    value <- tryCatch(
                        lmm_test_trait(pr, fit),
                        error = function(e) list(
                            burden_beta = NA_real_, burden_p = NA_real_,
                            skat_p = NA_real_, skat_method = '',
                            status = 'test_error'
                        )
                    )
                }
                tested_rows <- tested_rows + 1L
                if (is.finite(value$burden_p)) finite_burden <- finite_burden + 1L
                if (is.finite(value$skat_p)) finite_skat <- finite_skat + 1L
                st <- as.character(value$status)
                status_counts[st] <- ifelse(is.na(status_counts[st]),
                                            1L, status_counts[st] + 1L)
                out[[length(out) + 1L]] <- list(
                    gene = gene, chrom = chrom, position = position,
                    mask = mask, trait = trait,
                    n_samples = as.integer(fit$n_samples),
                    n_variants_input = pr$n_variants_input,
                    n_variants_tested = pr$n_variants_tested,
                    n_missing = pr$n_missing,
                    n_carriers = pr$n_carriers,
                    burden_beta = value$burden_beta,
                    burden_p = value$burden_p,
                    skat_p = value$skat_p,
                    skat_method = value$skat_method,
                    status = st
                )
            }
        }
        if (length(out)) {
            tab <- data.table::rbindlist(out, use.names = TRUE, fill = TRUE)
            tab <- tab[, required_columns, with = FALSE]
            data.table::fwrite(tab, output_path, sep = '\t',
                               append = !first, col.names = first, na = 'NA')
            first <- FALSE
        }
    }
    if (first) stop('No gene tests were written')
    audit$tested_rows <- tested_rows
    audit$finite_burden <- finite_burden
    audit$finite_skat <- finite_skat
    audit$status_ok <- ifelse(is.na(status_counts['ok']), 0L, status_counts['ok'])
    audit$status_skat_liu_fallback <- ifelse(
        is.na(status_counts['skat_liu_fallback']), 0L,
        status_counts['skat_liu_fallback'])
    audit$status_no_polymorphic_variants <- ifelse(
        is.na(status_counts['no_polymorphic_variants']), 0L,
        status_counts['no_polymorphic_variants'])
    audit$status_other <- tested_rows -
        audit$status_ok - audit$status_skat_liu_fallback -
        audit$status_no_polymorphic_variants
    data.table::fwrite(audit, audit_path, sep = '\t', na = 'NA')
    invisible(list(audit = audit, status_counts = status_counts))
}
