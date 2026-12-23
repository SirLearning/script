# Prepare the single genomic-kinship LMM null shared by all panels and both
# masks.  This process is run once; it does not read any panel BED or variant
# mask metadata.  The output table has trait, n_samples, h2, n_pcs, va, ve,
# converged, boundary, null_method, delta, loglik and the four source SHA-256
# fields required by the H-team report.  No K identity or null_id is written.
#
# The RDS is an implementation handoff to the shard runner.  It contains the
# restricted eigenbasis per distinct trait complete-case sample set and the
# per-trait REML fit, but not the kinship matrix itself.

run_lmm_null <- function(k_file, fam_file, phenotype_path, pca_path,
                         output_tsv, output_rds, expected_k_sha256 = NULL,
                         compress = FALSE) {
    if (file.exists(output_tsv) || file.exists(output_rds)) {
        stop('Refusing to overwrite LMM null output')
    }
    if (!requireNamespace('SKAT', quietly = TRUE)) {
        stop('SKAT is required: set R_LIBS_USER to the 26run SKAT Rlib')
    }
    data.table::setDTthreads(1L)

    fam <- data.table::fread(fam_file, header = FALSE)
    if (ncol(fam) < 2L) stop('Invalid fam file')
    ids <- as.character(fam[[2L]])
    if (anyNA(ids) || anyDuplicated(ids)) stop('Fam IDs are missing or duplicated')

    k_sha256 <- lmm_kinship_sha256(k_file)
    if (!is.null(expected_k_sha256) && nzchar(as.character(expected_k_sha256))) {
        if (!identical(tolower(k_sha256), tolower(as.character(expected_k_sha256)))) {
            stop('Kinship file sha256 does not match the expected value')
        }
    }
    kinship <- lmm_read_kinship(k_file, ids, check_psd = TRUE)
    input <- lmm_read_pheno_pcs(ids, phenotype_path, pca_path)
    traits <- input$traits
    q <- 1L + ncol(input$x)
    if (length(ids) <= q + 1L) stop('Insufficient samples for the LMM null')

    set_keys <- character(0)
    set_ids <- list()
    set_complete <- list()
    set_traits <- list()
    trait_info <- list()

    for (trait in traits) {
        y <- as.numeric(input$pheno[[trait]][input$pi])
        complete <- is.finite(y) & rowSums(!is.finite(input$x)) == 0L
        if (sum(complete) <= q + 1L) {
            stop('Trait ', trait, ' has insufficient complete cases')
        }
        if (length(unique(y[complete])) < 2L) {
            stop('Trait has no variation in complete cases: ', trait)
        }
        complete_ids <- ids[complete]
        key <- digest::digest(paste(complete_ids, collapse = '\n'),
                              algo = 'sha256', serialize = FALSE)
        idx <- match(key, set_keys)
        if (is.na(idx)) {
            idx <- length(set_keys) + 1L
            set_keys <- c(set_keys, key)
            set_ids[[idx]] <- complete_ids
            set_complete[[idx]] <- complete
            set_traits[[idx]] <- character(0)
        } else if (!identical(complete_ids, set_ids[[idx]])) {
            stop('Hash collision between distinct trait sample sets')
        }
        set_traits[[idx]] <- c(set_traits[[idx]], trait)
        trait_info[[trait]] <- list(
            y_complete = y[complete],
            complete = complete,
            set = idx
        )
    }

    sample_sets <- vector('list', length(set_ids))
    trait_fits <- list()
    for (i in seq_along(set_ids)) {
        complete <- set_complete[[i]]
        X <- cbind(1, input$x[complete, , drop = FALSE])
        if (qr(X)$rank != q) stop('LMM covariate design is rank deficient')
        K <- kinship$K[complete, complete, drop = FALSE]
        eig <- lmm_restricted_eig(K, X)
        n <- nrow(X)
        sample_sets[[i]] <- list(
            sample_ids = set_ids[[i]],
            X = X,
            U = eig$vectors,
            lambda = eig$values,
            n = n,
            q = q
        )
        for (trait in set_traits[[i]]) {
            y <- trait_info[[trait]]$y_complete
            eta <- as.numeric(crossprod(eig$vectors, y))
            fit <- lmm_reml_from_eig(eta, eig$values, n, q)
            d <- fit$va * eig$values + fit$ve
            if (any(!is.finite(d)) || any(d <= 0)) {
                stop('Invalid null covariance diagonal for trait ', trait)
            }
            trait_fits[[trait]] <- list(
                trait = trait,
                sample_set = i,
                n_samples = n,
                n = n,
                q = q,
                va = fit$va,
                ve = fit$ve,
                delta = fit$delta,
                h2 = fit$va / (fit$va + fit$ve),
                loglik = fit$loglik,
                converged = fit$converged,
                boundary = fit$boundary,
                eta = eta,
                d = d,
                yPy = sum(eta * eta / d)
            )
        }
    }

    # Preserve the phenotype trait order in the table and the RDS.
    trait_fits <- trait_fits[traits]
    fit_ok <- vapply(trait_fits,
                     function(x) isTRUE(x$converged) || isTRUE(x$boundary),
                     logical(1))
    if (!all(fit_ok)) {
        stop('Null REML fit failed to converge or reach an exact boundary for: ',
             paste(traits[!fit_ok], collapse = ', '))
    }

    result <- list(
        version = 1L,
        all_ids = ids,
        traits = traits,
        sample_sets = sample_sets,
        trait_fits = trait_fits,
        meta = list(
            n_all = length(ids),
            n_traits = length(traits),
            q = q,
            pc_names = input$pc_names,
            k_file = basename(k_file),
            k_sha256 = k_sha256,
            fam_sha256 = lmm_sha256_file(fam_file),
            phenotype_sha256 = lmm_sha256_file(phenotype_path),
            pca_sha256 = lmm_sha256_file(pca_path),
            k_min_eigen = kinship$meta$min_eigen,
            k_symmetrized = kinship$meta$symmetrized
        )
    )
    meta <- result$meta
    # Hash columns are copied from the RDS meta so table and RDS cannot drift.
    null_table <- data.frame(
        trait = traits,
        n_samples = vapply(trait_fits, function(x) as.integer(x$n_samples), integer(1)),
        h2 = vapply(trait_fits, function(x) x$h2, numeric(1)),
        n_pcs = length(input$pc_names),
        va = vapply(trait_fits, function(x) x$va, numeric(1)),
        ve = vapply(trait_fits, function(x) x$ve, numeric(1)),
        converged = vapply(trait_fits, function(x) isTRUE(x$converged), logical(1)),
        boundary = vapply(trait_fits, function(x) isTRUE(x$boundary), logical(1)),
        null_method = 'GenomicKinshipNull',
        delta = vapply(trait_fits, function(x) x$delta, numeric(1)),
        loglik = vapply(trait_fits, function(x) x$loglik, numeric(1)),
        k_sha256 = meta$k_sha256,
        fam_sha256 = meta$fam_sha256,
        phenotype_sha256 = meta$phenotype_sha256,
        pca_sha256 = meta$pca_sha256,
        stringsAsFactors = FALSE
    )
    if (!all(c('trait', 'n_samples', 'h2') %in% names(null_table))) {
        stop('Internal error: null table is missing required columns')
    }

    saveRDS(result, output_rds, compress = compress)
    data.table::fwrite(null_table, output_tsv, sep = '\t', na = 'NA')
    invisible(list(null = result, table = null_table))
}
