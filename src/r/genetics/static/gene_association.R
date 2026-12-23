# Quantitative gene-level burden and SKAT for one sample-aligned genotype matrix.
# Input dosages must already count the chosen WAP minor allele; rows are samples.

gene_result_status <- function(burden_p, skat_p, warnings=character(), converged=TRUE) {
    if (length(burden_p) != 1L || !is.finite(burden_p) || burden_p < 0 || burden_p > 1) return('burden_singular')
    if (length(skat_p) != 1L || !is.finite(skat_p) || skat_p < 0 || skat_p > 1) return('skat_invalid')
    if (length(warnings)) return('skat_warning')
    if (!isTRUE(converged)) return('skat_nonconverged')
    'ok'
}

prepare_gene_null <- function(trait, covariates, sample_ids) {
    covariates <- as.matrix(covariates)
    trait <- as.numeric(trait)
    sample_ids <- as.character(sample_ids)
    if (nrow(covariates) != length(trait) || length(sample_ids) != length(trait) ||
        anyNA(sample_ids) || anyDuplicated(sample_ids)) stop('Invalid sample IDs or covariate dimensions')
    complete <- is.finite(trait) & rowSums(!is.finite(covariates)) == 0L
    y <- trait[complete]
    x <- covariates[complete, , drop=FALSE]
    design <- cbind(1, x)
    if (length(y) <= ncol(design) + 1L || qr(design)$rank != ncol(design)) {
        stop('Null model is singular or has insufficient samples')
    }
    if (length(unique(y)) < 2L) stop('Trait has no variation in complete cases')
    null_data <- data.frame(y=y, x)
    skat <- SKAT::SKAT_Null_Model(y ~ ., data=null_data, out_type='C')
    structure(list(sample_ids=sample_ids, trait=trait, covariates=covariates,
                   complete=complete, y=y, design=design, skat=skat), class='gene_null')
}

gene_association <- function(genotypes, trait, covariates, skat_null=NULL,
                             sample_ids) {
    genotypes <- as.matrix(genotypes)
    covariates <- as.matrix(covariates)
    trait <- as.numeric(trait)
    sample_ids <- as.character(sample_ids)
    if (is.null(rownames(genotypes)) || !identical(rownames(genotypes), sample_ids)) {
        stop('Genotype row names must match actual sample IDs in order')
    }
    if (nrow(genotypes) != length(trait) || nrow(covariates) != length(trait)) {
        stop('Genotypes, trait, and covariates must have the same sample count')
    }
    if (any(!is.na(genotypes) & (!is.finite(genotypes) | genotypes < 0 | genotypes > 2))) {
        stop('Genotypes must be missing or finite dosages in [0, 2]')
    }
    if (is.null(skat_null)) skat_null <- prepare_gene_null(trait, covariates, sample_ids)
    if (!inherits(skat_null, 'gene_null') || !identical(skat_null$sample_ids, sample_ids) ||
        !identical(skat_null$trait, trait) || !identical(skat_null$covariates, covariates)) {
        stop('Cached null model does not match sample IDs, order, trait, and covariates')
    }
    z <- genotypes[skat_null$complete, , drop=FALSE]
    y <- skat_null$y
    design <- skat_null$design
    result <- list(n_samples=length(y), n_variants_input=ncol(z), n_variants_tested=0L,
                   n_missing=sum(is.na(z)), n_carriers=0L, burden_beta=NA_real_,
                   burden_p=NA_real_, burden_zero_beta=NA_real_, burden_zero_p=NA_real_,
                   skat_p=NA_real_, skat_reported_davies_p=NA_real_, skat_liu_p=NA_real_,
                   skat_converged=NA, skat_method='', skat_warning='',
                   status='no_polymorphic_variants')
    if (!ncol(z)) return(result)
    means <- colMeans(z, na.rm=TRUE)
    keep <- is.finite(means) & vapply(seq_len(ncol(z)), function(j) {
        observed <- z[!is.na(z[, j]), j]
        length(unique(observed)) > 1L
    }, logical(1))
    if (!any(keep)) return(result)
    z <- z[, keep, drop=FALSE]
    means <- means[keep]
    result$n_variants_tested <- ncol(z)
    result$n_carriers <- sum(rowSums(z, na.rm=TRUE) > 0)
    z_zero <- z
    z_zero[is.na(z_zero)] <- 0
    for (j in seq_len(ncol(z))) z[is.na(z[, j]), j] <- means[j]
    fit_score <- function(score) {
        full <- cbind(design, score)
        fit <- lm.fit(full, y)
        if (fit$rank != ncol(full)) return(c(beta=NA_real_, p=NA_real_))
        df <- length(y) - ncol(full)
        se <- sqrt(sum(fit$residuals^2) / df * chol2inv(qr.R(fit$qr))[ncol(full), ncol(full)])
        beta <- unname(fit$coefficients[ncol(full)])
        c(beta=beta, p=if (is.finite(se) && se > 0) 2 * pt(-abs(beta / se), df) else NA_real_)
    }
    primary <- fit_score(rowSums(z))
    legacy <- fit_score(rowSums(z_zero))
    result$burden_beta <- unname(primary['beta'])
    result$burden_p <- unname(primary['p'])
    result$burden_zero_beta <- unname(legacy['beta'])
    result$burden_zero_p <- unname(legacy['p'])
    warnings <- character()
    skat <- withCallingHandlers(SKAT::SKAT(z, skat_null$skat, kernel='linear.weighted', method='davies',
                       weights.beta=c(1,25), impute.method='fixed', is_dosage=TRUE,
                       missing_cutoff=1, max_maf=1), warning=function(w) {
                           warnings <<- c(warnings, conditionMessage(w))
                           invokeRestart('muffleWarning')
                       })
    if (skat$param$n.marker != ncol(z) || skat$param$n.marker.test != ncol(z)) {
        stop('SKAT tested a different number of variants from the burden test')
    }
    result$skat_reported_davies_p <- if (length(skat$p.value) == 1L) skat$p.value else NA_real_
    result$skat_liu_p <- if (length(skat$param$liu_pval) == 1L) skat$param$liu_pval else NA_real_
    result$skat_converged <- if (length(skat$param$Is_Converged) == 1L) skat$param$Is_Converged == 1 else NA
    if (isTRUE(result$skat_converged)) {
        result$skat_p <- result$skat_reported_davies_p
        result$skat_method <- if (ncol(z) == 1L) 'single_variant_liu' else 'davies'
    } else {
        fallback <- withCallingHandlers(SKAT::SKAT(z, skat_null$skat, kernel='linear.weighted', method='liu.mod',
                           weights.beta=c(1,25), impute.method='fixed', is_dosage=TRUE,
                           missing_cutoff=1, max_maf=1), warning=function(w) {
                               warnings <<- c(warnings, conditionMessage(w))
                               invokeRestart('muffleWarning')
                           })
        if (fallback$param$n.marker != ncol(z) || fallback$param$n.marker.test != ncol(z)) {
            stop('SKAT fallback tested a different number of variants')
        }
        result$skat_p <- if (length(fallback$p.value) == 1L) fallback$p.value else NA_real_
        result$skat_method <- 'liu_mod_fallback'
    }
    result$skat_warning <- paste(unique(warnings), collapse='; ')
    result$status <- gene_result_status(result$burden_p, result$skat_p, warnings, TRUE)
    if (identical(result$status, 'ok') && !isTRUE(result$skat_converged)) result$status <- 'skat_liu_fallback'
    result
}
