source('src/r/genetics/static/gene_association.R')
source('src/r/genetics/static/gene_bed_analysis.R')

# Shards are deterministic, disjoint, and cover all genes exactly once.
genes <- paste0('gene', 1:23)
shards <- lapply(0:3, function(i) partition_gene_ids(genes, i, 4))
stopifnot(identical(sort(unlist(shards)), sort(genes)), !anyDuplicated(unlist(shards)))
stopifnot(identical(shards[[1]], partition_gene_ids(rev(genes), 0, 4)))

# A missing minor-allele call is mean-imputed within the trait's complete cases.
genotypes <- matrix(c(0, 0, 1, NA, 2, 0, 1, 0), ncol=1)
trait <- c(1, 2, 4, 3, 8, 1, 5, 2)
covariates <- matrix(c(0, 1, 2, 1, 2, 0, 1, 2), ncol=1)
ids <- paste0('sample', seq_along(trait))
rownames(genotypes) <- ids
result <- gene_association(genotypes, trait, covariates, sample_ids=ids)
imputed <- genotypes[, 1]
imputed[is.na(imputed)] <- mean(imputed, na.rm=TRUE)
expected <- summary(lm(trait ~ imputed + covariates))$coefficients['imputed', ]
stopifnot(isTRUE(all.equal(result$burden_beta, unname(expected['Estimate']), tolerance=1e-10)))
stopifnot(isTRUE(all.equal(result$burden_p, unname(expected['Pr(>|t|)']), tolerance=1e-10)))

# SKAT uses the same complete-case mean-imputed matrix and standard beta weights.
null_data <- data.frame(y=trait, x1=covariates[, 1])
null <- SKAT::SKAT_Null_Model(y ~ ., data=null_data, out_type='C')
expected_skat <- SKAT::SKAT(matrix(imputed, ncol=1), null, kernel='linear.weighted',
                            method='davies', weights.beta=c(1,25), impute.method='fixed',
                            is_dosage=TRUE, missing_cutoff=1, max_maf=1)$p.value
stopifnot(isTRUE(all.equal(result$skat_p, expected_skat, tolerance=1e-10)))

# An unvalidated cached null model must not be accepted for a different ordering.
rejected <- tryCatch({
    gene_association(genotypes, trait, covariates, skat_null=null, sample_ids=ids)
    FALSE
}, error=function(e) TRUE)
stopifnot(rejected)

# A valid reusable null is bound to sample IDs, trait values and covariates.
cached <- prepare_gene_null(trait, covariates, ids)
cached_result <- gene_association(genotypes, trait, covariates, cached, ids)
stopifnot(isTRUE(all.equal(cached_result$skat_p, result$skat_p, tolerance=1e-10)))
permuted <- tryCatch({
    gene_association(genotypes, trait, covariates, cached, rev(ids))
    FALSE
}, error=function(e) TRUE)
stopifnot(permuted)
genotype_permuted <- tryCatch({
    gene_association(genotypes[rev(seq_along(ids)), , drop=FALSE], trait, covariates, cached, ids)
    FALSE
}, error=function(e) TRUE)
stopifnot(genotype_permuted)

# Trait and covariate missingness select identical cases for both methods.
trait_na <- trait
trait_na[1] <- NA_real_
cov_na <- covariates
cov_na[2, 1] <- NA_real_
multi <- cbind(genotypes, c(0, 1, 0, 1, 0, 1, 0, 1))
filtered <- gene_association(multi, trait_na, cov_na, sample_ids=ids)
stopifnot(filtered$n_samples == 6L, filtered$n_variants_tested == 2L)
take <- which(is.finite(trait_na) & is.finite(cov_na[, 1]))
observed <- multi[take, , drop=FALSE]
for (j in seq_len(ncol(observed))) observed[is.na(observed[, j]), j] <- mean(observed[, j], na.rm=TRUE)
expected_multi <- summary(lm(trait_na[take] ~ rowSums(observed) + cov_na[take, 1]))$coefficients[2, ]
stopifnot(isTRUE(all.equal(filtered$burden_beta, unname(expected_multi['Estimate']), tolerance=1e-10)))
stopifnot(isTRUE(all.equal(filtered$burden_p, unname(expected_multi['Pr(>|t|)']), tolerance=1e-10)))

# Constant and entirely missing variants carry no testable association.
constant <- cbind(rep(NA_real_, 8), rep(0, 8))
rownames(constant) <- ids
empty <- gene_association(constant, trait, covariates, sample_ids=ids)
stopifnot(empty$status == 'no_polymorphic_variants', empty$n_variants_tested == 0L)

# A rank-deficient null is rejected instead of producing an apparently valid p-value.
singular <- tryCatch({
    gene_association(genotypes, trait, cbind(covariates, covariates), sample_ids=ids)
    FALSE
}, error=function(e) TRUE)
stopifnot(singular)

# A burden score collinear with a covariate is not labeled as a successful test.
collinear <- matrix(covariates[, 1], ncol=1, dimnames=list(ids, NULL))
degenerate <- gene_association(collinear, trait, covariates, sample_ids=ids)
stopifnot(degenerate$status != 'ok', !is.finite(degenerate$burden_p))

# Invalid or numerically unreliable SKAT output is never labeled successful.
stopifnot(gene_result_status(0.2, NA_real_) == 'skat_invalid')
stopifnot(gene_result_status(0.2, 1.1) == 'skat_invalid')
stopifnot(gene_result_status(0.2, 0.3, warnings='numerical warning') == 'skat_warning')
stopifnot(gene_result_status(0.2, 0.3, converged=FALSE) == 'skat_nonconverged')
