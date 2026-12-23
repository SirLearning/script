# Optimized linear mixed-model gene tests for the v1.1 exon A/B/D panels.
#
# The K matrix and the per-trait REML null are fitted once and shared by all
# panels and both variant masks.  The shard runner only needs the null RDS, the
# panel BED, and the same variant metadata used by the 52run OLS scripts.
#
# Statistical model (per trait, complete-case sample set):
#   y = X beta + g + e,   g ~ N(0, sigma_g^2 K),  e ~ N(0, sigma_e^2 I)
# The REML null is represented in the restricted eigenbasis U of
# S (K + I) S, where S projects out the columns of X.  For every gene/mask we
# compute B = U^T Z once per sample set, then get both the GLS burden test and
# the SKAT score test for all traits in that sample set without forming P.
#
# This file intentionally contains only new LMM helpers; the 52run scripts are
# left unchanged.

lmm_skat_internal <- function(name) {
    get(name, envir = asNamespace('SKAT'))
}

lmm_sha256_file <- function(path) {
    if (!nzchar(path) || !file.exists(path)) {
        stop('Missing file for sha256: ', path)
    }
    digest::digest(file = path, algo = 'sha256')
}

# A GRM directory is allowed when it contains exactly one .grm.bin; the
# matching .grm.id (and optional .grm.N.bin) must live beside it.  This keeps
# a Nextflow path input able to stage the complete PLINK2/GCTA triplet.
lmm_resolve_gcta_bin <- function(path) {
    if (dir.exists(path)) {
        bins <- list.files(path, pattern = '\\.grm\\.bin$', full.names = TRUE)
        if (length(bins) != 1L) {
            stop('Kinship directory must contain exactly one .grm.bin file: ', path)
        }
        return(bins[[1L]])
    }
    path
}

# Single-file K formats are hashed directly.  A GCTA/PLINK binary input is
# hashed over both the .grm.bin and .grm.id so the handoff is unambiguous.
lmm_kinship_sha256 <- function(path) {
    p <- lmm_resolve_gcta_bin(path)
    is_bin <- grepl('\\.grm\\.bin$', p, ignore.case = TRUE) ||
        file.exists(paste0(p, '.grm.bin'))
    if (!is_bin) return(lmm_sha256_file(p))
    bin <- if (grepl('\\.grm\\.bin$', p, ignore.case = TRUE)) p else paste0(p, '.grm.bin')
    id <- sub('\\.grm\\.bin$', '.grm.id', bin, ignore.case = TRUE)
    if (!file.exists(id)) stop('GCTA/PLINK GRM is missing .grm.id: ', id)
    digest::digest(paste(c(lmm_sha256_file(bin), lmm_sha256_file(id)),
                         collapse = '\n'), algo = 'sha256', serialize = FALSE)
}

# Read the PLINK2/GCTA binary GRM triplet without an external dependency.
# The .grm.bin file is the row-wise lower triangle including the diagonal, as
# float32; the .grm.id file supplies the sample IIDs.  lmm_read_kinship then
# validates and reorders the matrix exactly as for an RDS or text matrix.
lmm_read_gcta_grm <- function(path) {
    bin <- path
    if (!grepl('\\.grm\\.bin$', path, ignore.case = TRUE)) {
        candidate <- paste0(path, '.grm.bin')
        if (file.exists(candidate)) {
            bin <- candidate
        } else {
            stop('GCTA/PLINK GRM prefix or .grm.bin file does not exist: ', path)
        }
    }
    prefix <- sub('\\.grm\\.bin$', '', bin, ignore.case = TRUE)
    id_file <- paste0(prefix, '.grm.id')
    if (!file.exists(id_file)) stop('GCTA/PLINK GRM is missing .grm.id: ', id_file)
    id_tab <- data.table::fread(id_file, header = FALSE, data.table = FALSE,
                                check.names = FALSE)
    if (ncol(id_tab) < 2L) stop('Invalid GCTA/PLINK .grm.id file')
    ids <- as.character(id_tab[[2L]])
    n <- length(ids)
    if (!n || anyNA(ids) || anyDuplicated(ids)) {
        stop('GCTA/PLINK .grm.id has missing or duplicate IDs')
    }
    expected <- as.numeric(n) * (as.numeric(n) + 1) / 2
    size <- file.info(bin)$size
    if (is.na(size) || size != expected * 4) {
        stop('GCTA/PLINK .grm.bin size does not match the .grm.id sample count')
    }
    n_file <- paste0(prefix, '.grm.N.bin')
    if (file.exists(n_file)) {
        n_size <- file.info(n_file)$size
        if (is.na(n_size) || n_size != expected * 4) {
            stop('GCTA/PLINK .grm.N.bin size does not match the .grm.id sample count')
        }
    }
    con <- file(bin, 'rb')
    on.exit(close(con), add = TRUE)
    values <- readBin(con, what = 'numeric', n = expected, size = 4L,
                      endian = 'little')
    if (length(values) != expected) stop('Could not read all GCTA/PLINK GRM values')
    K <- matrix(0, n, n)
    offset <- 0
    for (i in seq_len(n)) {
        K[i, seq_len(i)] <- values[offset + seq_len(i)]
        offset <- offset + i
    }
    K <- K + t(K)
    diag(K) <- diag(K) / 2
    list(ids = ids, K = K)
}

# The PSD tolerance mirrors the K team's GRM eigenvalue check (1e-5); a
# marker-built GRM can have a tiny negative eigenvalue from float rounding.
lmm_read_kinship <- function(path, expected_ids, check_psd = TRUE,
                             sym_tol = 1e-6, psd_tol = 1e-5) {
    expected_ids <- as.character(expected_ids)
    if (!length(expected_ids) || anyNA(expected_ids) ||
        any(!nzchar(expected_ids)) || anyDuplicated(expected_ids)) {
        stop('expected_ids must be a non-empty, unique character vector')
    }
    path <- lmm_resolve_gcta_bin(path)
    if (!file.exists(path) && !file.exists(paste0(path, '.grm.bin'))) {
        stop('Kinship file does not exist: ', path)
    }

    object <- NULL
    if (grepl('\\.rds$', path, ignore.case = TRUE)) {
        object <- readRDS(path)
    } else if (grepl('\\.grm\\.bin$', path, ignore.case = TRUE) ||
               file.exists(paste0(path, '.grm.bin'))) {
        object <- lmm_read_gcta_grm(path)
    } else {
        tab <- data.table::fread(path, header = TRUE, data.table = FALSE,
                                 check.names = FALSE)
        if (ncol(tab) < 2L) stop('Kinship table must have an ID column and at least one sample column')
        k_ids <- as.character(tab[[1L]])
        if (anyNA(k_ids) || anyDuplicated(k_ids)) stop('Kinship table has missing or duplicate row IDs')
        col_ids <- names(tab)[-1L]
        if (anyDuplicated(col_ids) || !setequal(k_ids, col_ids)) {
            stop('Kinship table column IDs do not match row IDs')
        }
        K <- as.matrix(tab[, -1L, drop = FALSE])
        K <- K[, match(k_ids, col_ids), drop = FALSE]
        object <- list(ids = k_ids, K = K)
    }

    if (is.list(object) && all(c('ids', 'K') %in% names(object))) {
        k_ids <- as.character(object$ids)
        K <- object$K
    } else if (is.matrix(object)) {
        K <- object
        k_ids <- rownames(K)
        if (is.null(k_ids)) stop('Kinship matrix needs row names or an ids field')
        k_ids <- as.character(k_ids)
    } else {
        stop('Kinship RDS must be a matrix or a list with ids and K')
    }

    if (!is.matrix(K)) K <- as.matrix(K)
    if (!is.numeric(K) && !is.integer(K)) stop('Kinship values must be numeric')
    storage.mode(K) <- 'double'
    if (length(k_ids) != nrow(K) || nrow(K) != ncol(K)) {
        stop('Kinship dimensions and ID count do not agree')
    }
    if (anyNA(k_ids) || anyDuplicated(k_ids)) stop('Kinship IDs are missing or duplicated')
    if (anyNA(K) || any(!is.finite(K))) stop('Kinship contains NA/NaN/Inf')

    if (length(expected_ids) != length(k_ids) ||
        !setequal(expected_ids, k_ids)) {
        stop('Kinship IDs do not exactly match the BED fam IDs')
    }
    ord <- match(expected_ids, k_ids)
    K <- K[ord, ord, drop = FALSE]

    scale <- max(1, max(abs(K)))
    asym <- max(abs(K - t(K)))
    if (asym > sym_tol * scale) {
        stop('Kinship matrix is not symmetric (max asymmetry ', asym, ')')
    }
    if (asym > 0) K <- (K + t(K)) / 2

    min_eigen <- NA_real_
    if (isTRUE(check_psd)) {
        ev <- eigen(K, symmetric = TRUE, only.values = TRUE)$values
        min_eigen <- min(ev)
        if (min_eigen < -psd_tol * scale) {
            stop('Kinship matrix is not positive semidefinite (minimum eigenvalue ',
                 min_eigen, ')')
        }
    }
    dimnames(K) <- list(expected_ids, expected_ids)
    list(
        K = K,
        ids = expected_ids,
        meta = list(
            n = length(expected_ids),
            min_eigen = min_eigen,
            asymmetry = asym,
            symmetrized = asym > 0
        )
    )
}

lmm_read_pheno_pcs <- function(ids, phenotype_path, pca_path) {
    ids <- as.character(ids)
    pheno <- data.table::fread(phenotype_path, na.strings = c('NA', ''))
    pcs <- data.table::fread(pca_path)
    pc_names <- paste0('PC', seq_len(10L))
    if (!all(c('IID') %in% names(pheno)) ||
        !all(c('#IID', pc_names) %in% names(pcs))) {
        stop('Missing phenotype or PC columns')
    }
    if (anyDuplicated(pheno$IID) || anyDuplicated(pcs[['#IID']])) {
        stop('Duplicate phenotype or PC sample IDs')
    }
    pi <- match(ids, pheno$IID)
    ci <- match(ids, pcs[['#IID']])
    if (anyNA(ci) || nrow(pcs) != length(ids)) {
        stop('PC IDs do not exactly match BED samples')
    }
    x <- as.matrix(pcs[ci, ..pc_names])
    storage.mode(x) <- 'double'
    if (any(!is.finite(x))) stop('Nonfinite PC values')
    traits <- setdiff(names(pheno), 'IID')
    if (!length(traits)) stop('Phenotype table has no trait columns')
    list(pheno = pheno, pcs = pcs, x = x, traits = traits,
         pi = pi, ci = ci, pc_names = pc_names)
}

# Restricted eigenbasis matching SKAT:::emma.eigen.R.wo.Z(K, X).
# No invariance of col(X) under K is required: X only needs full column rank,
# and K need not commute with X or map col(X) into itself.  The restriction is
# formed through the rank-r projection S, so the same eigenproblem is exact for
# arbitrary K and X.
lmm_restricted_eig <- function(K, X) {
    K <- as.matrix(K)
    X <- as.matrix(X)
    storage.mode(K) <- 'double'
    storage.mode(X) <- 'double'
    n <- nrow(K)
    if (nrow(X) != n) stop('K and X row counts differ')
    q <- ncol(X)
    if (n <= q + 1L) stop('Too few samples for the covariate design')
    if (qr(X)$rank != q) stop('Covariate design is rank deficient')
    S <- diag(n) - X %*% solve(crossprod(X)) %*% t(X)
    M <- S %*% (K + diag(n)) %*% S
    eig <- eigen(M, symmetric = TRUE)
    if (is.complex(eig$values)) stop('Restricted eigenproblem returned complex values')
    r <- n - q
    values <- eig$values[seq_len(r)] - 1
    vectors <- eig$vectors[, seq_len(r), drop = FALSE]
    if (any(!is.finite(values)) || any(!is.finite(vectors))) {
        stop('Restricted eigenbasis contains nonfinite values')
    }
    list(values = values, vectors = vectors)
}

# REML profile likelihood in the EMMA parameterisation, matching
# SKAT_NULL_emmaX's grid and boundary search.  This is the restricted
# log-likelihood up to the constant 0.5*log|X'X| relative to the dense form
# -0.5*(r*log(2*pi) + log|V| + log|X'V^-1 X| + y'Py), where r = n - q.
lmm_reml_from_eig <- function(eta, lambda, n, q,
                              ngrids = 100L, llim = -10, ulim = 10,
                              esp = 1e-10) {
    eta <- as.numeric(eta)
    lambda <- as.numeric(lambda)
    r <- n - q
    if (length(eta) != r || length(lambda) != r) {
        stop('Eigenbasis dimensions do not match n - q')
    }
    eta2 <- eta * eta
    logdelta <- (0:ngrids) / ngrids * (ulim - llim) + llim
    m <- length(logdelta)
    delta <- exp(logdelta)
    lambdas <- matrix(lambda, r, m) + matrix(delta, r, m, byrow = TRUE)
    etasq <- matrix(eta2, r, m)
    sums <- colSums(etasq / lambdas)
    LL <- 0.5 * (r * (log(r / (2 * pi)) - 1 - log(sums)) -
                     colSums(log(lambdas)))
    dLL <- 0.5 * delta * (r * colSums(etasq / (lambdas * lambdas)) / sums -
                              colSums(1 / lambdas))

    reml_ll <- function(logd) {
        d <- exp(logd)
        ld <- lambda + d
        s <- sum(eta2 / ld)
        0.5 * (r * (log(r / (2 * pi)) - 1 - log(s)) - sum(log(ld)))
    }
    reml_dll <- function(logd) {
        ld <- lambda + exp(logd)
        s <- sum(eta2 / ld)
        0.5 * (r * sum(eta2 / (ld * ld)) / s - sum(1 / ld))
    }

    optlogdelta <- numeric(0)
    optLL <- numeric(0)
    if (dLL[1L] < esp) {
        optlogdelta <- c(optlogdelta, llim)
        optLL <- c(optLL, reml_ll(llim))
    }
    if (dLL[m - 1L] > -esp) {
        optlogdelta <- c(optlogdelta, ulim)
        optLL <- c(optLL, reml_ll(ulim))
    }
    for (i in seq_len(m - 1L)) {
        if ((dLL[i] * dLL[i + 1L] < -esp * esp) &&
            dLL[i] > 0 && dLL[i + 1L] < 0) {
            root <- uniroot(reml_dll, lower = logdelta[i],
                            upper = logdelta[i + 1L])$root
            optlogdelta <- c(optlogdelta, root)
            optLL <- c(optLL, reml_ll(root))
        }
    }
    converged <- length(optlogdelta) > 0L
    if (!converged) {
        # Numerical safety for a pathological profile; normal SKAT runs always
        # find a boundary or an interior maximum.
        j <- which.max(LL)
        optlogdelta <- logdelta[j]
        optLL <- LL[j]
    }
    maxlogdelta <- optlogdelta[which.max(optLL)]
    maxdelta <- exp(maxlogdelta)
    maxLL <- max(optLL)
    maxva <- sum(eta2 / (lambda + maxdelta)) / r
    maxve <- maxva * maxdelta
    if (!is.finite(maxva) || !is.finite(maxve) || maxva < 0 || maxve < 0) {
        stop('REML fit returned invalid variance components')
    }
    boundary <- maxdelta <= exp(llim) * (1 + 1e-8) ||
        maxdelta >= exp(ulim) * (1 - 1e-8)
    list(va = maxva, ve = maxve, delta = maxdelta, loglik = maxLL,
         converged = converged, boundary = boundary)
}

lmm_fit_null <- function(y, X, K, ids = NULL, eig = NULL) {
    y <- as.numeric(y)
    X <- as.matrix(X)
    K <- as.matrix(K)
    n <- length(y)
    if (nrow(X) != n || nrow(K) != n || ncol(K) != n) {
        stop('y, X and K dimensions do not agree')
    }
    if (is.null(ids)) ids <- paste0('sample', seq_len(n))
    ids <- as.character(ids)
    if (length(ids) != n || anyDuplicated(ids)) stop('Invalid sample IDs')
    if (!is.null(eig)) {
        if (length(eig$values) != n - ncol(X) ||
            nrow(eig$vectors) != n) {
            stop('Supplied eigenbasis does not match n - q')
        }
    } else {
        eig <- lmm_restricted_eig(K, X)
    }
    eta <- as.numeric(crossprod(eig$vectors, y))
    fit <- lmm_reml_from_eig(eta, eig$values, n, ncol(X))
    d <- fit$va * eig$values + fit$ve
    if (any(!is.finite(d)) || any(d <= 0)) stop('Invalid null covariance diagonal')
    yPy <- sum(eta * eta / d)
    h2 <- fit$va / (fit$va + fit$ve)
    structure(list(
        sample_ids = ids,
        n = n,
        q = ncol(X),
        X = X,
        U = eig$vectors,
        lambda = eig$values,
        eta = eta,
        d = d,
        yPy = yPy,
        va = fit$va,
        ve = fit$ve,
        delta = fit$delta,
        h2 = h2,
        loglik = fit$loglik,
        converged = fit$converged
    ), class = 'lmm_null')
}

# Compute B = U^T Z, adaptively using a sparse multiplication when the
# imputed dosage matrix is mostly zero.  U is dense, Z_imp is n x m.
lmm_crossprod_dosage <- function(U, Z_imp) {
    U <- as.matrix(U)
    Z_imp <- as.matrix(Z_imp)
    if (nrow(U) != nrow(Z_imp)) stop('U and Z_imp row counts differ')
    if (!length(Z_imp)) return(matrix(numeric(0), nrow = ncol(U), ncol = 0L))
    if (!requireNamespace('Matrix', quietly = TRUE)) {
        return(crossprod(U, Z_imp))
    }
    density <- sum(Z_imp != 0) / length(Z_imp)
    if (is.finite(density) && density < 0.5) {
        zsp <- Matrix::Matrix(Z_imp, sparse = TRUE)
        out <- Matrix::crossprod(Matrix::Matrix(U, sparse = FALSE), zsp)
        return(as.matrix(out))
    }
    crossprod(U, Z_imp)
}

# Filter, mean-impute and cross-product one gene/mask/sample-set matrix.
# Z_raw is already restricted to the trait complete-case sample set and is in
# BED order.  The 52run filter is kept exactly: a variant is tested when at
# least two distinct observed dosages exist; missing values are replaced by the
# complete-case mean before MAF and kernel computation.
lmm_prepare_mask <- function(Z_raw, U) {
    Z_raw <- as.matrix(Z_raw)
    U <- as.matrix(U)
    n <- nrow(Z_raw)
    if (nrow(U) != n) stop('Z and U row counts differ')
    m_input <- ncol(Z_raw)
    if (!is.finite(m_input) || m_input < 0) stop('Invalid variant matrix')
    n_missing <- sum(is.na(Z_raw))
    if (m_input == 0L) {
        return(list(
            n_variants_input = 0L,
            n_variants_tested = 0L,
            n_missing = 0L,
            n_carriers = 0L,
            B = NULL, weights = numeric(0), b = numeric(0),
            score_norm = 0, maf = numeric(0), keep = logical(0)
        ))
    }
    if (any(Z_raw < 0 | Z_raw > 2, na.rm = TRUE)) {
        stop('Dosages must be in [0, 2] or missing')
    }
    means <- colMeans(Z_raw, na.rm = TRUE)
    keep <- is.finite(means) & vapply(seq_len(m_input), function(j) {
        v <- Z_raw[!is.na(Z_raw[, j]), j]
        length(unique(v)) > 1L
    }, logical(1))
    m_tested <- sum(keep)
    if (m_tested == 0L) {
        return(list(
            n_variants_input = as.integer(m_input),
            n_variants_tested = 0L,
            n_missing = as.integer(n_missing),
            n_carriers = 0L,
            B = NULL, weights = numeric(0), b = numeric(0),
            score_norm = 0, maf = numeric(0), keep = keep
        ))
    }
    Z <- Z_raw[, keep, drop = FALSE]
    means <- means[keep]
    n_carriers <- sum(rowSums(Z, na.rm = TRUE) > 0)
    Z_imp <- Z
    na_idx <- which(is.na(Z_imp), arr.ind = TRUE)
    if (nrow(na_idx)) Z_imp[na_idx] <- means[na_idx[, 2L]]
    B <- lmm_crossprod_dosage(U, Z_imp)
    maf <- colMeans(Z_imp) / 2
    weights <- stats::dbeta(maf, 1, 25)
    weights[!is.finite(weights) | maf <= 0 | maf >= 1] <- 0
    # The beta weights are trait-independent, so preweight once here and reuse
    # the result for every trait in this sample set.
    B_weighted <- sweep(B, 2L, weights, '*')
    b <- rowSums(B)
    score_norm <- sqrt(sum(rowSums(Z_imp)^2))
    list(
        n_variants_input = as.integer(m_input),
        n_variants_tested = as.integer(m_tested),
        n_missing = as.integer(n_missing),
        n_carriers = as.integer(n_carriers),
        B = B, B_weighted = B_weighted, weights = weights, b = b,
        score_norm = score_norm, maf = maf, keep = keep
    )
}

# SKAT p-value handling for a precomputed Q and W = Z_w^T P Z_w.
lmm_skat_from_qw <- function(Q, W, n_variants, force_fallback = FALSE) {
    n_variants <- as.integer(n_variants)
    if (!is.finite(Q) || !is.matrix(W) || nrow(W) != ncol(W)) {
        return(list(p = NA_real_, method = '', status = 'skat_invalid',
                    reported_davies_p = NA_real_, liu_p = NA_real_,
                    converged = FALSE))
    }
    davies <- NULL
    if (!isTRUE(force_fallback)) {
        davies <- tryCatch(
            SKAT::Get_Davies_PVal(as.matrix(Q), W),
            error = function(e) NULL
        )
    }
    reported <- NA_real_
    liu_p <- NA_real_
    converged <- FALSE
    if (!is.null(davies)) {
        reported <- as.numeric(davies$p.value)[1L]
        liu_p <- as.numeric(davies$param$liu_pval)[1L]
        conv <- as.numeric(davies$param$Is_Converged)[1L]
        converged <- isTRUE(conv == 1)
    }
    valid <- function(p) is.finite(p) && p >= 0 && p <= 1
    p <- NA_real_
    method <- ''
    status <- 'skat_invalid'
    fallback_used <- FALSE

    if (n_variants == 1L && converged && valid(reported)) {
        p <- reported
        method <- 'single_variant_liu'
        status <- 'ok'
    } else if (n_variants > 1L && converged && valid(reported)) {
        p <- reported
        method <- 'davies'
        status <- 'ok'
    } else {
        fallback <- tryCatch(
            lmm_skat_internal('Get_Liu_PVal.MOD')(as.matrix(Q), W),
            error = function(e) NULL
        )
        if (!is.null(fallback)) {
            fb_p <- as.numeric(fallback$p.value)[1L]
            if (valid(fb_p)) {
                p <- fb_p
                method <- 'liu_mod_fallback'
                status <- 'skat_liu_fallback'
                fallback_used <- TRUE
            }
        }
    }
    list(p = p, method = method, status = status,
         reported_davies_p = reported, liu_p = liu_p,
         converged = converged, fallback_used = fallback_used)
}

lmm_score_skat_preweighted <- function(B_weighted, trait_null,
                                        force_fallback = FALSE) {
    Bw <- as.matrix(B_weighted)
    if (nrow(Bw) != length(trait_null$eta)) {
        stop('Preweighted SKAT design and null model dimensions do not agree')
    }
    if (!ncol(Bw)) {
        return(list(Q = NA_real_, W = NULL, p = NA_real_, method = '',
                    status = 'no_polymorphic_variants',
                    reported_davies_p = NA_real_, liu_p = NA_real_,
                    converged = FALSE, fallback_used = FALSE))
    }
    qvec <- crossprod(Bw, trait_null$eta / trait_null$d)
    Q <- sum(qvec * qvec) / 2
    W <- crossprod(Bw, Bw / trait_null$d)
    res <- lmm_skat_from_qw(Q, W, ncol(Bw), force_fallback = force_fallback)
    list(Q = as.numeric(Q), W = W, p = res$p, method = res$method,
         status = res$status, reported_davies_p = res$reported_davies_p,
         liu_p = res$liu_p, converged = res$converged,
         fallback_used = res$fallback_used)
}

lmm_score_skat <- function(B, weights, trait_null, force_fallback = FALSE) {
    B <- as.matrix(B)
    weights <- as.numeric(weights)
    if (nrow(B) != length(trait_null$eta) || ncol(B) != length(weights)) {
        stop('B, weights and null model dimensions do not agree')
    }
    if (!ncol(B)) {
        return(list(Q = NA_real_, W = NULL, p = NA_real_, method = '',
                    status = 'no_polymorphic_variants',
                    reported_davies_p = NA_real_, liu_p = NA_real_,
                    converged = FALSE, fallback_used = FALSE))
    }
    lmm_score_skat_preweighted(sweep(B, 2L, weights, '*'), trait_null,
                               force_fallback = force_fallback)
}

# The REML null supplies the covariance shape through d.  The residual scale
# is re-estimated from the full whitened model (equivalently, the full-model
# residual rss and df), so with K = I this reproduces the 52run lm burden
# estimate and p-value rather than a fixed-null score test.
lmm_burden <- function(b, trait_null, score_norm = NA_real_) {
    b <- as.numeric(b)
    if (length(b) != length(trait_null$eta)) stop('Burden score dimension mismatch')
    eta <- trait_null$eta
    d <- trait_null$d
    denom <- sum(b * b / d)
    numer <- sum(b * eta / d)
    beta <- NA_real_
    p <- NA_real_
    se <- NA_real_
    singular <- !is.finite(denom) || denom <= 0 ||
        !is.finite(numer) ||
        (is.finite(score_norm) && score_norm > 0 &&
             sqrt(sum(b * b)) <= sqrt(.Machine$double.eps) * score_norm)
    if (!singular) {
        beta <- numer / denom
        rss <- trait_null$yPy - numer * numer / denom
        df <- trait_null$n - trait_null$q - 1L
        tol <- .Machine$double.eps * max(1, trait_null$yPy)
        if (rss < 0 && rss > -tol) rss <- 0
        if (is.finite(rss) && rss >= 0 && df > 0) {
            phi <- rss / df
            se <- sqrt(phi / denom)
            if (is.finite(beta) && is.finite(se) && se > 0) {
                p <- 2 * stats::pt(-abs(beta / se), df = df)
            }
        }
    }
    list(beta = beta, p = p, se = se, denom = denom, numer = numer,
         singular = singular)
}

lmm_test_trait <- function(prep, trait_null) {
    if (prep$n_variants_tested == 0L) {
        return(list(
            burden_beta = NA_real_, burden_p = NA_real_,
            skat_p = NA_real_, skat_method = '',
            status = 'no_polymorphic_variants'
        ))
    }
    burden <- lmm_burden(prep$b, trait_null, prep$score_norm)
    skat <- if (!is.null(prep$B_weighted)) {
        lmm_score_skat_preweighted(prep$B_weighted, trait_null)
    } else {
        lmm_score_skat(prep$B, prep$weights, trait_null)
    }
    status <- if (burden$singular || !is.finite(burden$p)) {
        'burden_singular'
    } else if (!is.finite(skat$p)) {
        'skat_invalid'
    } else if (identical(skat$status, 'skat_liu_fallback')) {
        'skat_liu_fallback'
    } else {
        'ok'
    }
    list(
        burden_beta = burden$beta,
        burden_p = burden$p,
        skat_p = skat$p,
        skat_method = skat$method,
        status = status
    )
}

# Convenience single-gene interface.  genotypes must already be restricted to
# the trait complete-case samples and have those sample IDs as row names.
lmm_gene_test <- function(genotypes, trait_null, sample_ids = NULL) {
    genotypes <- as.matrix(genotypes)
    if (is.null(sample_ids)) sample_ids <- trait_null$sample_ids
    sample_ids <- as.character(sample_ids)
    if (is.null(rownames(genotypes)) ||
        !identical(rownames(genotypes), sample_ids)) {
        stop('Genotype row names do not match the trait complete-case samples')
    }
    if (!identical(sample_ids, trait_null$sample_ids)) {
        stop('Genotype sample IDs do not match the null model')
    }
    prep <- lmm_prepare_mask(genotypes, trait_null$U)
    res <- lmm_test_trait(prep, trait_null)
    c(list(
        n_samples = length(sample_ids),
        n_variants_input = prep$n_variants_input,
        n_variants_tested = prep$n_variants_tested,
        n_missing = prep$n_missing,
        n_carriers = prep$n_carriers
    ), res)
}
