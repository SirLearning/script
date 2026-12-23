source('src/r/genetics/static/lmm_association.R')
source('src/r/genetics/static/gene_association.R')

# Kinship loading accepts an RDS matrix, validates IDs, and returns the K in
# the exact BED/fam sample order.
set.seed(1)
n <- 6
ids <- paste0('sample', seq_len(n))
A <- matrix(rnorm(n * n), n, n)
K <- tcrossprod(A)
diag(K) <- diag(K) + 1
dimnames(K) <- list(ids, ids)
perm <- c(3, 1, 6, 2, 5, 4)
k_ids <- ids[perm]
k_perm <- K[perm, perm]
dimnames(k_perm) <- list(k_ids, k_ids)
k_rds <- tempfile(fileext = '.rds')
saveRDS(list(ids = k_ids, K = k_perm), k_rds)
loaded <- lmm_read_kinship(k_rds, ids)
stopifnot(isTRUE(all.equal(loaded$K, K, tolerance = 1e-12)))
stopifnot(identical(rownames(loaded$K), ids), identical(colnames(loaded$K), ids))

k_tsv <- tempfile(fileext = '.tsv')
k_table <- data.frame(IID = k_ids, k_perm, check.names = FALSE)
data.table::fwrite(k_table, k_tsv, sep = '\t')
loaded_tsv <- lmm_read_kinship(k_tsv, ids)
stopifnot(isTRUE(all.equal(loaded_tsv$K, K, tolerance = 1e-12)))

# K-team grm.py writes a TSV with header IID + sample IDs, IID rows, and
# single-precision-scale values (%.7g).  Accept that exact matrix layout.
k_tsv_single <- tempfile(fileext = '.tsv')
k_single <- data.frame(IID = k_ids, signif(k_perm, 7L), check.names = FALSE)
data.table::fwrite(k_single, k_tsv_single, sep = '\t')
loaded_single <- lmm_read_kinship(k_tsv_single, ids)
stopifnot(identical(loaded_single$ids, ids),
          max(abs(loaded_single$K - K)) < 1e-5)

# The K team's PLINK2/GCTA binary triplet is read as a row-wise float32 lower
# triangle; both the .grm.bin path and the prefix are accepted.
gcta_prefix <- tempfile()
gcta_lt <- numeric(n * (n + 1) / 2)
pos <- 0L
for (i in seq_len(n)) {
    gcta_lt[pos + seq_len(i)] <- k_perm[i, seq_len(i)]
    pos <- pos + i
}
data.table::fwrite(data.frame(FID = 0, IID = k_ids),
                   paste0(gcta_prefix, '.grm.id'), sep = '\t',
                   col.names = FALSE)
con <- file(paste0(gcta_prefix, '.grm.bin'), 'wb')
writeBin(as.numeric(gcta_lt), con, size = 4L, endian = 'little')
close(con)
con <- file(paste0(gcta_prefix, '.grm.N.bin'), 'wb')
writeBin(as.numeric(rep(100, length(gcta_lt))), con, size = 4L,
         endian = 'little')
close(con)
loaded_gcta <- lmm_read_kinship(paste0(gcta_prefix, '.grm.bin'), ids)
loaded_gcta_prefix <- lmm_read_kinship(gcta_prefix, ids)
stopifnot(isTRUE(all.equal(loaded_gcta$K, K, tolerance = 1e-5)))
stopifnot(isTRUE(all.equal(loaded_gcta_prefix$K, K, tolerance = 1e-5)))

gcta_dir <- tempfile()
dir.create(gcta_dir)
copied <- file.copy(paste0(gcta_prefix, c('.grm.bin', '.grm.id', '.grm.N.bin')),
                    gcta_dir)
stopifnot(all(copied))
loaded_gcta_dir <- lmm_read_kinship(gcta_dir, ids)
stopifnot(isTRUE(all.equal(loaded_gcta_dir$K, K, tolerance = 1e-5)))
stopifnot(identical(lmm_kinship_sha256(paste0(gcta_prefix, '.grm.bin')),
                    lmm_kinship_sha256(gcta_prefix)),
          identical(lmm_kinship_sha256(gcta_prefix),
                    lmm_kinship_sha256(gcta_dir)))
stopifnot(inherits(tryCatch(lmm_read_kinship(k_rds, ids[-1]), error = function(e) e),
                   'error'))
asymmetric <- K
asymmetric[1, 2] <- asymmetric[1, 2] + 1
k_bad <- tempfile(fileext = '.rds')
saveRDS(list(ids = ids, K = asymmetric), k_bad)
stopifnot(inherits(tryCatch(lmm_read_kinship(k_bad, ids), error = function(e) e),
                   'error'))
not_psd <- diag(n)
not_psd[1, 1] <- -1
k_psd <- tempfile(fileext = '.rds')
saveRDS(list(ids = ids, K = not_psd), k_psd)
stopifnot(inherits(tryCatch(lmm_read_kinship(k_psd, ids), error = function(e) e),
                   'error'))

# REML null matches SKAT_NULL_emmaX for a nontrivial K and restricted basis.
set.seed(11)
n <- 80
q <- 3
X <- cbind(1, matrix(rnorm(n * (q - 1)), n, q - 1))
y <- as.numeric(X %*% c(1, 0.3, -0.2) + rnorm(n))
A <- matrix(rnorm(n * 2), n, 2)
K <- tcrossprod(A) / 2 + diag(0.5, n)
eig <- lmm_restricted_eig(K, X)
fit <- lmm_reml_from_eig(crossprod(eig$vectors, y), eig$values, n, q)
ref <- SKAT::SKAT_NULL_emmaX(y ~ ., data = data.frame(y = y, X[, -1, drop = FALSE]),
                              K = K, Is.GetEigenResult = TRUE)
stopifnot(isTRUE(all.equal(c(fit$va, fit$ve, fit$loglik),
                           c(ref$va, ref$ve, ref$LL), tolerance = 1e-8)))
stopifnot(max(abs(sort(eig$values) - sort(ref$eig.R$values))) < 1e-8)

# Direct noncommuting K vs X case: K neither commutes with the X projection
# nor preserves col(X); no K-invariance of the covariate space is assumed or
# used by the restricted eigenbasis.
QX <- X %*% solve(crossprod(X)) %*% t(X)
stopifnot(max(abs(K %*% QX - QX %*% K)) > 1e-6)
KX_projected <- X %*% solve(crossprod(X), crossprod(X, K %*% X))
stopifnot(max(abs(K %*% X - KX_projected)) > 1e-6)

null <- lmm_fit_null(y, X, K, ids = paste0('s', seq_len(n)))
P <- null$U %*% (diag(1 / null$d) %*% t(null$U))
stopifnot(max(abs(P - ref$P)) < 1e-10)

# Dense reference using V = va*K + ve*I, with no eigendecomposition shortcuts.
r <- n - q
V <- fit$va * K + fit$ve * diag(n)
V_inv <- solve(V)
XVX_inv <- solve(crossprod(X, V_inv %*% X))
P_dense <- V_inv - V_inv %*% X %*% XVX_inv %*% t(X) %*% V_inv
stopifnot(max(abs(P - P_dense)) < 1e-9)
stopifnot(isTRUE(all.equal(null$yPy, as.numeric(crossprod(y, P_dense %*% y)),
                           tolerance = 1e-10)))

logdetV <- as.numeric(determinant(V, logarithm = TRUE)$modulus)
logdetXVX <- as.numeric(determinant(crossprod(X, V_inv %*% X),
                                    logarithm = TRUE)$modulus)
logdetXX <- as.numeric(determinant(crossprod(X), logarithm = TRUE)$modulus)
yPy_dense <- as.numeric(crossprod(y, P_dense %*% y))
dense_ll <- -0.5 * (r * log(2 * pi) + logdetV + logdetXVX + yPy_dense)
stopifnot(abs((fit$loglik - dense_ll) - 0.5 * logdetXX) < 1e-8,
          abs(-2 * fit$loglik -
              (r * log(2 * pi) + logdetV + logdetXVX + yPy_dense - logdetXX)) < 1e-8)

# With K=I and the matched null, the LMM burden and SKAT results reproduce the
# 52run OLS burden and SKAT implementation exactly.
set.seed(12)
n <- 100
q <- 3
X <- cbind(1, matrix(rnorm(n * (q - 1)), n, q - 1))
y <- as.numeric(X %*% c(1, 0.3, -0.2) + rnorm(n))
ids <- paste0('s', seq_len(n))
Z <- matrix(0, n, 6)
Z[sample(n, 15), 1] <- 1
Z[sample(n, 10), 2] <- 2
Z[sample(n, 8), 3] <- 1
Z[sample(n, 5), 4] <- 1
Z[1:10, 5] <- NA
Z[sample(n, 20), 6] <- 1
rownames(Z) <- ids
existing <- gene_association(Z, y, X[, -1, drop = FALSE], sample_ids = ids)
null_i <- lmm_fit_null(y, X, diag(n), ids = ids)
our <- lmm_gene_test(Z, null_i, ids)
stopifnot(isTRUE(all.equal(existing$burden_beta, our$burden_beta, tolerance = 1e-10)))
stopifnot(isTRUE(all.equal(existing$burden_p, our$burden_p, tolerance = 1e-10)))
stopifnot(isTRUE(all.equal(existing$skat_p, our$skat_p, tolerance = 1e-9)))
stopifnot(identical(existing$skat_method, our$skat_method),
          identical(existing$status, our$status))
stopifnot(existing$n_samples == our$n_samples,
          existing$n_variants_input == our$n_variants_input,
          existing$n_variants_tested == our$n_variants_tested,
          existing$n_missing == our$n_missing,
          existing$n_carriers == our$n_carriers)

# The burden residual scale is computed after adding the burden in whitened
# GLS with n - q - 1 residual df (multiplying the covariance), not from the
# REML null scale.  This is what makes the K = I statistic match the 52run lm
# t and p exactly.
prep_i <- lmm_prepare_mask(Z, null_i$U)
burden_i <- lmm_burden(prep_i$b, null_i, prep_i$score_norm)
Zk <- Z[, prep_i$keep, drop = FALSE]
means_i <- colMeans(Z, na.rm = TRUE)[prep_i$keep]
for (j in seq_len(ncol(Zk))) Zk[is.na(Zk[, j]), j] <- means_i[j]
S_i <- rowSums(Zk)
lm_i <- summary(stats::lm(y ~ S_i + X[, -1, drop = FALSE]))$coefficients['S_i', ]
stopifnot(isTRUE(all.equal(burden_i$se, unname(lm_i[2]), tolerance = 1e-10)),
          isTRUE(all.equal(burden_i$beta / burden_i$se, unname(lm_i[3]),
                           tolerance = 1e-10)),
          isTRUE(all.equal(burden_i$p, unname(lm_i[4]), tolerance = 1e-10)))

single <- lmm_gene_test(Z[, 1, drop = FALSE], null_i, ids)
existing_single <- gene_association(Z[, 1, drop = FALSE], y, X[, -1, drop = FALSE],
                                    sample_ids = ids)
stopifnot(identical(single$skat_method, 'single_variant_liu'),
          isTRUE(all.equal(single$skat_p, existing_single$skat_p, tolerance = 1e-9)))

constant <- cbind(rep(0, n), rep(NA_real_, n))
rownames(constant) <- ids
empty <- lmm_gene_test(constant, null_i, ids)
stopifnot(empty$status == 'no_polymorphic_variants',
          empty$n_variants_tested == 0L,
          empty$n_variants_input == 2L,
          is.na(empty$skat_p), is.na(empty$burden_p))

# Order, sample and dosage validation are enforced at the public interface.
stopifnot(inherits(tryCatch(lmm_gene_test(Z[rev(seq_len(n)), , drop = FALSE], null_i, ids),
                            error = function(e) e), 'error'))
stopifnot(inherits(tryCatch(lmm_gene_test(Z, null_i, rev(ids)), error = function(e) e),
                   'error'))
bad <- Z
bad[1, 1] <- 3
stopifnot(inherits(tryCatch(lmm_gene_test(bad, null_i, ids), error = function(e) e),
                   'error'))

# A burden score collinear with a covariate is not labeled as a successful test.
cov_discrete <- rep(c(0, 1, 2), length.out = n)
null_collinear <- lmm_fit_null(y, cbind(1, cov_discrete, X[, 3]),
                               diag(n), ids = ids)
collinear <- matrix(cov_discrete, ncol = 1, dimnames = list(ids, NULL))
degenerate <- lmm_gene_test(collinear, null_collinear, ids)
stopifnot(degenerate$status != 'ok', !is.finite(degenerate$burden_p))

# A nontrivial K is used by both tests, checked against an independent dense P.
set.seed(21)
n <- 70
q <- 3
X <- cbind(1, matrix(rnorm(n * (q - 1)), n, q - 1))
ids <- paste0('s', seq_len(n))
A <- matrix(rnorm(n * 2), n, 2)
K <- tcrossprod(A) / 2 + diag(0.4, n)
y <- as.numeric(X %*% c(1, -0.2, 0.4) + A %*% c(0.5, -0.3) + rnorm(n))
null_k <- lmm_fit_null(y, X, K, ids = ids)
Z <- matrix(0, n, 4)
Z[sample(n, 12), 1] <- 1
Z[sample(n, 8), 2] <- 2
Z[sample(n, 6), 3] <- 1
Z[sample(n, 15), 4] <- 1
Z[1:7, 2] <- NA
Z[8, 4] <- NA
rownames(Z) <- ids
prep <- lmm_prepare_mask(Z, null_k$U)
our <- lmm_test_trait(prep, null_k)

means <- colMeans(Z, na.rm = TRUE)
keep <- is.finite(means) & vapply(seq_len(ncol(Z)), function(j) {
    length(unique(Z[!is.na(Z[, j]), j])) > 1L
}, logical(1))
Zk <- Z[, keep, drop = FALSE]
means <- means[keep]
for (j in seq_len(ncol(Zk))) Zk[is.na(Zk[, j]), j] <- means[j]
V <- null_k$va * K + null_k$ve * diag(n)
V_inv <- solve(V)
XVX_inv <- solve(t(X) %*% V_inv %*% X)
dense_P <- V_inv - V_inv %*% X %*% XVX_inv %*% t(X) %*% V_inv
S <- rowSums(Zk)
res <- dense_P %*% y
den <- as.numeric(t(S) %*% dense_P %*% S)
num <- as.numeric(t(S) %*% res)
beta <- num / den
rss <- as.numeric(t(y) %*% res - num^2 / den)
phi <- rss / (n - q - 1)
se <- sqrt(phi / den)
bp <- 2 * pt(-abs(beta / se), df = n - q - 1)
w <- stats::dbeta(colMeans(Zk) / 2, 1, 25)
Zw <- sweep(Zk, 2, w, '*')
qvec <- t(Zw) %*% res
Q <- sum(qvec^2) / 2
W <- t(Zw) %*% dense_P %*% Zw
ref_skat <- SKAT::Get_Davies_PVal(matrix(Q, 1, 1), W)$p.value
skat <- lmm_score_skat(prep$B, prep$weights, null_k)
stopifnot(isTRUE(all.equal(skat$Q, Q, tolerance = 1e-8)),
          isTRUE(all.equal(skat$W, W, tolerance = 1e-8)))
stopifnot(isTRUE(all.equal(our$burden_beta, beta, tolerance = 1e-8)))
stopifnot(isTRUE(all.equal(our$burden_p, bp, tolerance = 1e-8)))
stopifnot(isTRUE(all.equal(our$skat_p, ref_skat, tolerance = 1e-8)))

# Adaptive sparse cross-product agrees with the dense cross-product.
U <- matrix(rnorm(n * 10), n, 10)
Zsp <- matrix(0, n, 3)
Zsp[sample(n, 8), 1] <- 1
Zsp[sample(n, 5), 2] <- 2
Zsp[sample(n, 6), 3] <- 1
stopifnot(isTRUE(all.equal(lmm_crossprod_dosage(U, Zsp), crossprod(U, Zsp),
                           tolerance = 1e-12)))
Zmiss <- Zsp
Zmiss[1:5, 1] <- NA
Zmiss[1:5, 1] <- mean(Zmiss[, 1], na.rm = TRUE)
stopifnot(isTRUE(all.equal(lmm_crossprod_dosage(U, Zmiss), crossprod(U, Zmiss),
                           tolerance = 1e-12)))

# Liu fallback and the single-variant label follow the SKAT API.
davies <- lmm_skat_from_qw(2.5, matrix(1.2), 1L)
stopifnot(identical(davies$method, 'single_variant_liu'),
          identical(davies$status, 'ok'))
fallback <- lmm_skat_from_qw(Q, W, ncol(Zk), force_fallback = TRUE)
ref_fallback <- getFromNamespace('Get_Liu_PVal.MOD', 'SKAT')(matrix(Q, 1, 1), W)
stopifnot(identical(fallback$method, 'liu_mod_fallback'),
          identical(fallback$status, 'skat_liu_fallback'),
          isTRUE(all.equal(fallback$p, as.numeric(ref_fallback$p.value),
                           tolerance = 1e-10)))
