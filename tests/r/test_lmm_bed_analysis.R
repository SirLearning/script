source('src/r/genetics/static/lmm_association.R')
source('src/r/genetics/static/lmm_null.R')
source('src/r/genetics/static/lmm_bed_analysis.R')
source('src/r/genetics/static/gene_association.R')
source('src/r/genetics/static/gene_bed_analysis.R')

# Variant selection preserves the 52run coding/rare/allele/exclusion rules.
variant_ids <- paste0('v', 1:10)
sets <- data.frame(
    ID = variant_ids,
    Gene = c('g1', 'g1', 'g2', 'g2', 'g2', '-', 'g3', 'g3', 'g3', 'g3'),
    coding_mask = c('plof_high', 'protein_altering', 'protein_altering',
                    'protein_altering', 'protein_altering', 'plof_high',
                    'mis_consensus', 'protein_altering', 'protein_altering',
                    'protein_altering'),
    set_plof_rare_wap = c(TRUE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE,
                          FALSE, FALSE, FALSE),
    set_protein_altering_rare_both = c(TRUE, FALSE, TRUE, FALSE, TRUE, TRUE,
                                       FALSE, TRUE, FALSE, FALSE),
    stringsAsFactors = FALSE
)
bim <- data.frame(
    V1 = rep('1A', 10), V2 = variant_ids, V3 = 0, V4 = seq(100, 1000, 100),
    V5 = c(rep('A', 6), 'G', 'G', rep('A', 2)),
    V6 = c(rep('G', 6), 'A', 'A', rep('G', 2)),
    stringsAsFactors = FALSE
)
af <- data.frame(
    ID = variant_ids, REF = 'A', ALT = 'G',
    ALT_CTS = c(1, 10, 1, 1, 1, 1, 1, 199, 0, 0),
    OBS_CT = c(rep(200, 9), 0),
    stringsAsFactors = FALSE
)
wgs <- data.frame(
    ID = variant_ids, REF = 'A', ALT = 'G',
    ALT_CTS = c(1, 1, 1, 10, 1, 1, 1, 199, 1, 0),
    OBS_CT = c(rep(200, 9), 0),
    stringsAsFactors = FALSE
)
selection <- lmm_select_variants(sets, af, wgs, bim, exclude_ids = 'v5')
selected <- selection$selected
stopifnot(identical(selected$ID, c('v1', 'v3', 'v7', 'v8')))
stopifnot(identical(selected$flip, c(TRUE, TRUE, FALSE, TRUE)))
stopifnot(identical(selected$set_plof_rare_wap,
                    c(TRUE, FALSE, FALSE, FALSE)))
stopifnot(all(selected$set_protein_altering_rare_both))
audit <- selection$audit
stopifnot(audit$selected == 10L,
          audit$missing_gene == 1L,
          audit$missing_wap == 1L,
          audit$missing_wgs == 1L,
          audit$monomorphic_wap == 1L,
          audit$maf_at_least_1pct == 1L,
          audit$prior_plof_disagreements == 1L,
          audit$prior_protein_disagreements == 1L,
          audit$ambiguous_coding_candidates == 1L,
          audit$ambiguous_plof_removed == 0L,
          audit$ambiguous_protein_removed == 1L,
          audit$plof_eligible == 1L,
          audit$protein_eligible == 4L,
          audit$eligible == 4L)

# Allele mismatch and duplicate variant IDs are rejected before any BED read.
bim_bad <- bim
bim_bad$V5[1] <- 'C'
stopifnot(inherits(tryCatch(lmm_select_variants(sets, af, wgs, bim_bad,
                                                 exclude_ids = 'v5'),
                            error = function(e) e), 'error'))
af_dup <- rbind(af, af[1, ])
stopifnot(inherits(tryCatch(lmm_select_variants(sets, af_dup, wgs, bim,
                                                 exclude_ids = 'v5'),
                            error = function(e) e), 'error'))

# The 52run WGS rarity expression does not require a nonzero WGS minor count:
# a protein-altering variant with a rare WAP allele and a monomorphic WGS
# count (wn > 0) is eligible there and must remain eligible here.
sets_w <- data.frame(
    ID = 'v11', Gene = 'g4', coding_mask = 'protein_altering',
    set_plof_rare_wap = FALSE, set_protein_altering_rare_both = TRUE
)
bim_w <- data.frame(V1 = '1A', V2 = 'v11', V3 = 0, V4 = 1100,
                    V5 = 'A', V6 = 'G')
af_w <- data.frame(ID = 'v11', REF = 'A', ALT = 'G',
                   ALT_CTS = 1, OBS_CT = 200)
wgs_w <- data.frame(ID = 'v11', REF = 'A', ALT = 'G',
                    ALT_CTS = 0, OBS_CT = 200)
sel_w <- lmm_select_variants(sets_w, af_w, wgs_w, bim_w)
stopifnot(identical(sel_w$selected$ID, 'v11'),
          sel_w$audit$protein_eligible == 1L,
          sel_w$audit$eligible == 1L)

# Shard partitioning is deterministic, disjoint and covers each gene once.
genes <- paste0('gene', 1:17)
shards <- lapply(0:4, function(i) lmm_partition_gene_ids(genes, i, 5))
stopifnot(identical(sort(unlist(shards)), sort(genes)),
          !anyDuplicated(unlist(shards)),
          identical(shards[[1]], lmm_partition_gene_ids(rev(genes), 0, 5)))

# End-to-end synthetic BED null + two shards.  The K=I comparison also checks
# that every emitted row reproduces the original 52run burden/SKAT tests.
set.seed(42)
n <- 40
ids <- paste0('s', seq_len(n))
td <- tempfile()
dir.create(td)
write_bed <- function(path, dos) {
    n <- nrow(dos)
    p <- ncol(dos)
    con <- file(path, 'wb')
    on.exit(close(con), add = TRUE)
    writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)
    for (j in seq_len(p)) {
        nb <- ceiling(n / 4L)
        bytes <- raw(nb)
        for (b in seq_len(nb)) {
            byte <- 0L
            for (k in 1:4) {
                i <- (b - 1L) * 4L + k
                if (i > n) break
                d <- dos[i, j]
                code <- if (is.na(d)) 1L else if (d == 0) 3L else if (d == 1) 2L else if (d == 2) 0L else stop('Invalid test dosage')
                byte <- byte + bitwShiftL(code, 2L * (k - 1L))
            }
            bytes[b] <- as.raw(byte)
        }
        writeBin(bytes, con)
    }
}
alt_dos <- matrix(0L, n, 5)
alt_dos[1:5, 1] <- 1L
alt_dos[6:10, 1] <- 2L
alt_dos[1:8, 2] <- 1L
alt_dos[9:12, 2] <- 2L
alt_dos[1:7, 3] <- 1L
alt_dos[11, 1] <- NA_integer_
# v4 and v5 are deliberately all zero in the BED: v4 is polymorphic in the
# other mask metadata but not in the tested sample set; v5 makes g3 empty.
write_bed(file.path(td, 'A.bed'), 2L - alt_dos)
bim_out <- data.frame(V1 = rep('1A', 5), V2 = paste0('v', 1:5), V3 = 0,
                      V4 = seq(100, 500, 100), V5 = 'A', V6 = 'G',
                      stringsAsFactors = FALSE)
fam_out <- data.frame(FID = ids, IID = ids, PAT = 0, MAT = 0, SEX = 0,
                      PHENO = -9)
sets_out <- data.frame(
    ID = paste0('v', 1:5), Gene = c('g1', 'g1', 'g2', 'g2', 'g3'),
    coding_mask = c('plof_high', 'protein_altering', 'protein_altering',
                    'protein_altering', 'protein_altering'),
    set_plof_rare_wap = FALSE, set_protein_altering_rare_both = FALSE
)
af_out <- data.frame(ID = paste0('v', 1:5), REF = 'A', ALT = 'G',
                     ALT_CTS = 1, OBS_CT = 200)
wgs_out <- data.frame(ID = paste0('v', 1:5), REF = 'A', ALT = 'G',
                      ALT_CTS = 1, OBS_CT = 200)
data.table::fwrite(bim_out, file.path(td, 'A.bim'), sep = '\t', col.names = FALSE)
data.table::fwrite(fam_out, file.path(td, 'A.fam'), sep = '\t', col.names = FALSE)
data.table::fwrite(sets_out, file.path(td, 'sets.tsv'), sep = '\t')
data.table::fwrite(af_out, file.path(td, 'wap.tsv'), sep = '\t')
data.table::fwrite(wgs_out, file.path(td, 'wgs.tsv'), sep = '\t')
data.table::fwrite(data.frame(ID = character(0), stringsAsFactors = FALSE),
                   file.path(td, 'exclude.tsv'), sep = '\t')
X <- cbind(1, matrix(rnorm(n * 10), n, 10))
colnames(X) <- c('intercept', paste0('PC', 1:10))
y1 <- rnorm(n)
y2 <- rnorm(n)
y2[1:2] <- NA
pheno <- data.frame(IID = ids, y1 = y1, y2 = y2)
pcs <- data.frame('#IID' = ids, X[, -1, drop = FALSE], check.names = FALSE)
data.table::fwrite(pheno, file.path(td, 'pheno.tsv'), sep = '\t')
data.table::fwrite(pcs, file.path(td, 'pca.eigenvec'), sep = '\t')
K <- diag(n)
dimnames(K) <- list(ids, ids)
saveRDS(list(ids = ids, K = K), file.path(td, 'K.rds'))

null_result <- run_lmm_null(
    file.path(td, 'K.rds'), file.path(td, 'A.fam'),
    file.path(td, 'pheno.tsv'), file.path(td, 'pca.eigenvec'),
    file.path(td, 'abd.lmm.null.tsv'), file.path(td, 'abd.lmm.null.rds'))
null_table <- data.table::fread(file.path(td, 'abd.lmm.null.tsv'))
stopifnot(all(c('trait', 'n_samples', 'h2') %in% names(null_table)),
          nrow(null_table) == 2L,
          identical(names(null_table)[1:3], c('trait', 'n_samples', 'h2')),
          !('null_id' %in% names(null_table)),
          all(c('va', 've', 'converged', 'boundary') %in% names(null_table)),
          all(c('k_sha256', 'fam_sha256', 'phenotype_sha256',
                'pca_sha256') %in% names(null_table)),
          all(null_table$k_sha256 == lmm_kinship_sha256(file.path(td, 'K.rds'))),
          all(null_table$fam_sha256 == lmm_sha256_file(file.path(td, 'A.fam'))),
          all(null_table$phenotype_sha256 ==
              lmm_sha256_file(file.path(td, 'pheno.tsv'))),
          all(null_table$pca_sha256 ==
              lmm_sha256_file(file.path(td, 'pca.eigenvec'))),
          all(null_table$converged | null_table$boundary),
          is.logical(null_table$boundary),
          all(null_table$n_samples == c(40L, 38L)),
          all(null_table$n_pcs == 10L),
          all(null_table$null_method == 'GenomicKinshipNull'),
          all(null_table$converged),
          all(as.logical(null_table$boundary) ==
              (null_table$delta <= exp(-10) * (1 + 1e-8) |
               null_table$delta >= exp(10) * (1 - 1e-8))))
null_rds <- readRDS(file.path(td, 'abd.lmm.null.rds'))
stopifnot(length(null_rds$sample_sets) == 2L,
          identical(null_rds$traits, c('y1', 'y2')),
          all(null_table$k_sha256 == null_rds$meta$k_sha256),
          all(null_table$fam_sha256 == null_rds$meta$fam_sha256),
          all(null_table$phenotype_sha256 == null_rds$meta$phenotype_sha256),
          all(null_table$pca_sha256 == null_rds$meta$pca_sha256),
          is.null(null_rds$K),
          is.null(null_rds$sample_sets[[1L]]$K),
          all(c('sample_ids', 'U', 'lambda') %in%
              names(null_rds$sample_sets[[1L]])),
          all(c('eta', 'd', 'sample_set') %in%
              names(null_rds$trait_fits[[1L]])))

# Shards must use the cached null: no K read, no K eigendecomposition, and no
# null refit is allowed after the null RDS has been written.
kept_read_kinship <- lmm_read_kinship
kept_restricted_eig <- lmm_restricted_eig
kept_fit_null <- lmm_fit_null
shard_must_not <- function(...) stop('Shard unexpectedly read K or recomputed the null')
lmm_read_kinship <- shard_must_not
lmm_restricted_eig <- shard_must_not
lmm_fit_null <- shard_must_not

results <- list()
for (shard in 0:1) {
    result_path <- file.path(td, sprintf('A.shard%d.lmm.results.tsv', shard))
    audit_path <- file.path(td, sprintf('A.shard%d.lmm.audit.tsv', shard))
    run_lmm_bed(
        file.path(td, 'A.bed'), file.path(td, 'A.bim'),
        file.path(td, 'A.fam'), file.path(td, 'sets.tsv'),
        file.path(td, 'wap.tsv'), file.path(td, 'wgs.tsv'),
        file.path(td, 'pheno.tsv'), file.path(td, 'pca.eigenvec'),
        file.path(td, 'abd.lmm.null.rds'), result_path, audit_path,
        exclude_path = file.path(td, 'exclude.tsv'),
        exclude_sha = lmm_sha256_file(file.path(td, 'exclude.tsv')),
        panel = 'A', shard_index = shard, shard_count = 2L
    )
    results[[shard + 1L]] <- data.table::fread(result_path)
}
combined <- data.table::rbindlist(results)
required_columns <- c(
    'gene', 'chrom', 'position', 'mask', 'trait', 'n_samples',
    'n_variants_input', 'n_variants_tested', 'n_missing', 'n_carriers',
    'burden_beta', 'burden_p', 'skat_p', 'skat_method', 'status'
)
stopifnot(identical(names(combined), required_columns),
          nrow(combined) == 8L,
          !anyDuplicated(combined[, c('gene', 'mask', 'trait'), with = FALSE]),
          all(combined$status %in% c('ok', 'skat_liu_fallback',
                                     'no_polymorphic_variants')))

# Every row is compared with the original 52run function under K=I.
variant_cols <- list(
    'g1|plof_rare_wap' = 1L,
    'g1|protein_altering_rare_both' = c(1L, 2L),
    'g2|protein_altering_rare_both' = c(3L, 4L),
    'g3|protein_altering_rare_both' = 5L
)
trait_values <- list(y1 = y1, y2 = y2)
for (i in seq_len(nrow(combined))) {
    row <- combined[i]
    key <- paste(row$gene, row$mask, sep = '|')
    z <- alt_dos[, variant_cols[[key]], drop = FALSE]
    rownames(z) <- ids
    ref <- gene_association(z, trait_values[[row$trait]],
                            X[, -1, drop = FALSE], sample_ids = ids)
    stopifnot(row$n_samples == ref$n_samples,
              row$n_variants_input == ref$n_variants_input,
              row$n_variants_tested == ref$n_variants_tested,
              row$n_missing == ref$n_missing,
              row$n_carriers == ref$n_carriers,
              isTRUE(all.equal(row$burden_beta, ref$burden_beta,
                               tolerance = 1e-9)),
              isTRUE(all.equal(row$burden_p, ref$burden_p,
                               tolerance = 1e-9)),
              isTRUE(all.equal(row$skat_p, ref$skat_p,
                               tolerance = 1e-9)),
              identical(row$skat_method, ref$skat_method),
              identical(row$status, ref$status))
}

# A requested trait subset is honored without refitting the null.
subset_path <- file.path(td, 'A.subset.lmm.results.tsv')
subset_audit_path <- file.path(td, 'A.subset.lmm.audit.tsv')
run_lmm_bed(
    file.path(td, 'A.bed'), file.path(td, 'A.bim'),
    file.path(td, 'A.fam'), file.path(td, 'sets.tsv'),
    file.path(td, 'wap.tsv'), file.path(td, 'wgs.tsv'),
    file.path(td, 'pheno.tsv'), file.path(td, 'pca.eigenvec'),
    file.path(td, 'abd.lmm.null.rds'), subset_path, subset_audit_path,
    exclude_path = file.path(td, 'exclude.tsv'),
    exclude_sha = lmm_sha256_file(file.path(td, 'exclude.tsv')),
    panel = 'A', shard_index = 0L, shard_count = 1L, traits = 'y1'
)
subset_results <- data.table::fread(subset_path)
stopifnot(nrow(subset_results) == 4L,
          all(subset_results$trait == 'y1'))

# Existing-output and sample-order guards stop reruns before publication.
stopifnot(inherits(tryCatch(
    run_lmm_bed(
        file.path(td, 'A.bed'), file.path(td, 'A.bim'),
        file.path(td, 'A.fam'), file.path(td, 'sets.tsv'),
        file.path(td, 'wap.tsv'), file.path(td, 'wgs.tsv'),
        file.path(td, 'pheno.tsv'), file.path(td, 'pca.eigenvec'),
        file.path(td, 'abd.lmm.null.rds'),
        file.path(td, 'A.shard0.lmm.results.tsv'),
        file.path(td, 'A.shard0.lmm.audit.tsv'),
        exclude_path = file.path(td, 'exclude.tsv'),
        exclude_sha = lmm_sha256_file(file.path(td, 'exclude.tsv')),
        panel = 'A', shard_index = 0L, shard_count = 2L
    ), error = function(e) e), 'error'))
fam_reversed <- fam_out[rev(seq_len(n)), ]
data.table::fwrite(fam_reversed, file.path(td, 'A.rev.fam'),
                   sep = '\t', col.names = FALSE)
stopifnot(inherits(tryCatch(
    run_lmm_bed(
        file.path(td, 'A.bed'), file.path(td, 'A.bim'),
        file.path(td, 'A.rev.fam'), file.path(td, 'sets.tsv'),
        file.path(td, 'wap.tsv'), file.path(td, 'wgs.tsv'),
        file.path(td, 'pheno.tsv'), file.path(td, 'pca.eigenvec'),
        file.path(td, 'abd.lmm.null.rds'),
        file.path(td, 'A.rev.result.tsv'),
        file.path(td, 'A.rev.audit.tsv'),
        exclude_path = file.path(td, 'exclude.tsv'),
        exclude_sha = lmm_sha256_file(file.path(td, 'exclude.tsv')),
        panel = 'A', shard_index = 0L, shard_count = 2L
    ), error = function(e) e), 'error'))

lmm_read_kinship <- kept_read_kinship
lmm_restricted_eig <- kept_restricted_eig
lmm_fit_null <- kept_fit_null

# Projection reuse: two traits with the same complete-case sample set must
# invoke lmm_prepare_mask once per gene/mask, not once per trait.
shared_pheno <- data.frame(IID = ids, s1 = rnorm(n), s2 = rnorm(n))
shared_pheno_path <- file.path(td, 'shared.pheno.tsv')
data.table::fwrite(shared_pheno, shared_pheno_path, sep = '\t')
shared_null_tsv <- file.path(td, 'shared.null.tsv')
shared_null_rds <- file.path(td, 'shared.null.rds')
run_lmm_null(
    file.path(td, 'K.rds'), file.path(td, 'A.fam'),
    shared_pheno_path, file.path(td, 'pca.eigenvec'),
    shared_null_tsv, shared_null_rds)
kept_prepare_mask <- lmm_prepare_mask
prepare_calls <- 0L
lmm_prepare_mask <- function(...) {
    prepare_calls <<- prepare_calls + 1L
    kept_prepare_mask(...)
}
shared_result_path <- file.path(td, 'shared.lmm.results.tsv')
shared_audit_path <- file.path(td, 'shared.lmm.audit.tsv')
run_lmm_bed(
    file.path(td, 'A.bed'), file.path(td, 'A.bim'),
    file.path(td, 'A.fam'), file.path(td, 'sets.tsv'),
    file.path(td, 'wap.tsv'), file.path(td, 'wgs.tsv'),
    shared_pheno_path, file.path(td, 'pca.eigenvec'),
    shared_null_rds, shared_result_path, shared_audit_path,
    exclude_path = file.path(td, 'exclude.tsv'),
    exclude_sha = lmm_sha256_file(file.path(td, 'exclude.tsv')),
    panel = 'A', shard_index = 0L, shard_count = 1L
)
lmm_prepare_mask <- kept_prepare_mask
shared_results <- data.table::fread(shared_result_path)
stopifnot(nrow(shared_results) == 8L,
          prepare_calls == 4L,
          prepare_calls < nrow(shared_results))

# R2: production-like TSV K with expected digest, mismatch rejection, and a
# nonidentity K flowing from the null RDS into a shard result.
set.seed(123)
A_ni <- matrix(rnorm(n * 4), n, 4)
K_ni <- tcrossprod(A_ni) / 4 + diag(0.5, n)
dimnames(K_ni) <- list(ids, ids)
stopifnot(max(abs(K_ni - diag(n))) > 0.01)
ni_k_path <- file.path(td, 'wap.grm.matrix.tsv')
data.table::fwrite(data.frame(IID = ids, K_ni, check.names = FALSE),
                   ni_k_path, sep = '\t')
k_ni_loaded <- lmm_read_kinship(ni_k_path, ids, check_psd = FALSE)$K
k_ni_sha <- lmm_kinship_sha256(ni_k_path)
ni_null_tsv <- file.path(td, 'ni.null.tsv')
ni_null_rds <- file.path(td, 'ni.null.rds')
ni_null <- run_lmm_null(
    ni_k_path, file.path(td, 'A.fam'), file.path(td, 'pheno.tsv'),
    file.path(td, 'pca.eigenvec'), ni_null_tsv, ni_null_rds,
    expected_k_sha256 = k_ni_sha)$null

wrong_sha <- paste0(if (substr(k_ni_sha, 1L, 1L) == '0') '1' else '0',
                    substr(k_ni_sha, 2L, nchar(k_ni_sha)))
bad_null_tsv <- file.path(td, 'mismatch.null.tsv')
bad_null_rds <- file.path(td, 'mismatch.null.rds')
stopifnot(inherits(tryCatch(
    run_lmm_null(
        ni_k_path, file.path(td, 'A.fam'), file.path(td, 'pheno.tsv'),
        file.path(td, 'pca.eigenvec'), bad_null_tsv, bad_null_rds,
        expected_k_sha256 = wrong_sha),
    error = function(e) e), 'error'),
    !file.exists(bad_null_tsv), !file.exists(bad_null_rds))

ni_result_path <- file.path(td, 'A.ni.lmm.results.tsv')
ni_audit_path <- file.path(td, 'A.ni.lmm.audit.tsv')
run_lmm_bed(
    file.path(td, 'A.bed'), file.path(td, 'A.bim'),
    file.path(td, 'A.fam'), file.path(td, 'sets.tsv'),
    file.path(td, 'wap.tsv'), file.path(td, 'wgs.tsv'),
    file.path(td, 'pheno.tsv'), file.path(td, 'pca.eigenvec'),
    ni_null_rds, ni_result_path, ni_audit_path,
    exclude_path = file.path(td, 'exclude.tsv'),
    exclude_sha = lmm_sha256_file(file.path(td, 'exclude.tsv')),
    panel = 'A', shard_index = 0L, shard_count = 1L)
ni_results <- data.table::fread(ni_result_path)
stopifnot(nrow(ni_results) == 8L,
          all(ni_results$status %in% c('ok', 'skat_liu_fallback',
                                       'no_polymorphic_variants')))
ni_row <- ni_results[gene == 'g2' &
                     mask == 'protein_altering_rare_both' &
                     trait == 'y1']
stopifnot(nrow(ni_row) == 1L, ni_row$n_variants_tested == 1L)

# Independent dense burden reference for the nonidentity K null.
fit_ni <- ni_null$trait_fits[['y1']]
ss_ni <- fit_ni$sample_set
set_ids_ni <- ni_null$sample_sets[[ss_ni]]$sample_ids
idx_ni <- match(set_ids_ni, ids)
X_ni <- cbind(1, X[idx_ni, -1L, drop = FALSE])
y_ni <- y1[idx_ni]
z_ni <- as.numeric(alt_dos[idx_ni, 3L])
V_ni <- fit_ni$va * k_ni_loaded[idx_ni, idx_ni, drop = FALSE] +
    fit_ni$ve * diag(length(idx_ni))
V_ni_inv <- solve(V_ni)
XVX_ni_inv <- solve(crossprod(X_ni, V_ni_inv %*% X_ni))
P_ni <- V_ni_inv - V_ni_inv %*% X_ni %*% XVX_ni_inv %*%
    t(X_ni) %*% V_ni_inv
numer_ni <- as.numeric(crossprod(z_ni, P_ni %*% y_ni))
denom_ni <- as.numeric(crossprod(z_ni, P_ni %*% z_ni))
yPy_ni <- as.numeric(crossprod(y_ni, P_ni %*% y_ni))
beta_ni <- numer_ni / denom_ni
rss_ni <- yPy_ni - numer_ni^2 / denom_ni
df_ni <- length(y_ni) - ncol(X_ni) - 1L
se_ni <- sqrt((rss_ni / df_ni) / denom_ni)
p_ni <- 2 * pt(-abs(beta_ni / se_ni), df = df_ni)
stopifnot(isTRUE(all.equal(ni_row$burden_beta, beta_ni, tolerance = 1e-8)),
          isTRUE(all.equal(ni_row$burden_p, p_ni, tolerance = 1e-8)))

# Per-gene annotations can reuse a variant ID across genes, but each
# (ID, Gene) pair must be unique and each group keeps its own mask rows.
multi_sets <- data.frame(
    ID = c('v1', 'v3', 'v1', 'v3'),
    Gene = c('g1', 'g1', 'g2', 'g2'),
    coding_mask = c('protein_altering', 'plof_high', 'plof_high',
                    'protein_altering'),
    set_plof_rare_wap = FALSE, set_protein_altering_rare_both = FALSE,
    stringsAsFactors = FALSE
)
multi_sets_path <- file.path(td, 'multi.sets.tsv')
data.table::fwrite(multi_sets, multi_sets_path, sep = '\t')
multi_selection <- lmm_select_variants(multi_sets, af_out, wgs_out, bim_out)
stopifnot(
    nrow(multi_selection$selected) == 4L,
    identical(multi_selection$selected$ID, c('v1', 'v3', 'v1', 'v3')),
    identical(multi_selection$selected$Gene, c('g1', 'g1', 'g2', 'g2')),
    identical(multi_selection$selected$set_plof_rare_wap,
              c(FALSE, TRUE, TRUE, FALSE)),
    all(multi_selection$selected$set_protein_altering_rare_both),
    multi_selection$audit$eligible == 4L,
    multi_selection$audit$plof_eligible == 2L,
    multi_selection$audit$protein_eligible == 4L
)

# Conflicting annotations for an already-seen (ID, Gene) pair are duplicates,
# not additional rows; BIM, AF and WGS IDs stay unique.
dup_pair_sets <- rbind(
    multi_sets,
    data.frame(ID = 'v1', Gene = 'g1', coding_mask = 'plof_high',
               set_plof_rare_wap = TRUE,
               set_protein_altering_rare_both = TRUE,
               stringsAsFactors = FALSE)
)
dup_pair_path <- file.path(td, 'dup_pair.sets.tsv')
data.table::fwrite(dup_pair_sets, dup_pair_path, sep = '\t')
bim_dup <- rbind(bim_out, bim_out[1L, , drop = FALSE])
wgs_dup <- rbind(wgs_out, wgs_out[1L, , drop = FALSE])
stopifnot(
    inherits(tryCatch(lmm_select_variants(dup_pair_sets, af_out, wgs_out,
                                         bim_out),
                      error = function(e) e), 'error'),
    inherits(tryCatch(lmm_select_variants(multi_sets, af_out, wgs_dup,
                                         bim_out),
                      error = function(e) e), 'error'),
    inherits(tryCatch(lmm_select_variants(multi_sets, af_out, wgs_out,
                                         bim_dup),
                      error = function(e) e), 'error')
)

dup_gene_out <- file.path(td, 'dup_pair.gene.results.tsv')
dup_gene_audit <- file.path(td, 'dup_pair.gene.audit.tsv')
dup_gene_error <- tryCatch(run_gene_bed(
    bed_prefix = file.path(td, 'A'), sets_path = dup_pair_path,
    wap_counts_path = file.path(td, 'wap.tsv'),
    wgs_counts_path = file.path(td, 'wgs.tsv'),
    phenotype_path = file.path(td, 'pheno.tsv'),
    pca_path = file.path(td, 'pca.eigenvec'),
    output_path = dup_gene_out, audit_path = dup_gene_audit,
    exclude_path = file.path(td, 'exclude.tsv')
), error = function(e) e)
dup_lmm_out <- file.path(td, 'dup_pair.lmm.results.tsv')
dup_lmm_audit <- file.path(td, 'dup_pair.lmm.audit.tsv')
dup_lmm_error <- tryCatch(run_lmm_bed(
    bed_path = file.path(td, 'A.bed'),
    bim_path = file.path(td, 'A.bim'),
    fam_path = file.path(td, 'A.fam'),
    sets_path = dup_pair_path,
    wap_counts_path = file.path(td, 'wap.tsv'),
    wgs_counts_path = file.path(td, 'wgs.tsv'),
    phenotype_path = file.path(td, 'pheno.tsv'),
    pca_path = file.path(td, 'pca.eigenvec'),
    null_rds_path = file.path(td, 'abd.lmm.null.rds'),
    output_path = dup_lmm_out, audit_path = dup_lmm_audit,
    exclude_path = file.path(td, 'exclude.tsv'),
    exclude_sha = lmm_sha256_file(file.path(td, 'exclude.tsv')),
    panel = 'A', shard_index = 0L, shard_count = 1L
), error = function(e) e)
stopifnot(
    inherits(dup_gene_error, 'error'), inherits(dup_lmm_error, 'error'),
    !file.exists(dup_gene_out), !file.exists(dup_gene_audit),
    !file.exists(dup_lmm_out), !file.exists(dup_lmm_audit)
)

# Both readers must accept the reused IDs, preserve each gene's own mask
# annotations, and report the per-mask minimum position.  A gene-wide minimum
# would misplace g1's pLoF-only v3 row at 100 instead of 300.
gene_multi_out <- file.path(td, 'multi.gene.results.tsv')
gene_multi_audit <- file.path(td, 'multi.gene.audit.tsv')
run_gene_bed(
    bed_prefix = file.path(td, 'A'), sets_path = multi_sets_path,
    wap_counts_path = file.path(td, 'wap.tsv'),
    wgs_counts_path = file.path(td, 'wgs.tsv'),
    phenotype_path = file.path(td, 'pheno.tsv'),
    pca_path = file.path(td, 'pca.eigenvec'),
    output_path = gene_multi_out, audit_path = gene_multi_audit,
    exclude_path = file.path(td, 'exclude.tsv'),
    traits = 'y1', shard_index = 0L, shard_count = 1L
)
lmm_multi_out <- file.path(td, 'multi.lmm.results.tsv')
lmm_multi_audit <- file.path(td, 'multi.lmm.audit.tsv')
run_lmm_bed(
    bed_path = file.path(td, 'A.bed'),
    bim_path = file.path(td, 'A.bim'),
    fam_path = file.path(td, 'A.fam'),
    sets_path = multi_sets_path,
    wap_counts_path = file.path(td, 'wap.tsv'),
    wgs_counts_path = file.path(td, 'wgs.tsv'),
    phenotype_path = file.path(td, 'pheno.tsv'),
    pca_path = file.path(td, 'pca.eigenvec'),
    null_rds_path = file.path(td, 'abd.lmm.null.rds'),
    output_path = lmm_multi_out, audit_path = lmm_multi_audit,
    exclude_path = file.path(td, 'exclude.tsv'),
    exclude_sha = lmm_sha256_file(file.path(td, 'exclude.tsv')),
    panel = 'A', shard_index = 0L, shard_count = 1L, traits = 'y1'
)
gene_multi <- data.table::fread(gene_multi_out)
lmm_multi <- data.table::fread(lmm_multi_out)
expected_genes <- c('g1', 'g1', 'g2', 'g2')
expected_masks <- rep(c('plof_rare_wap',
                        'protein_altering_rare_both'), 2L)
expected_positions <- c(300L, 100L, 100L, 100L)
expected_n_input <- c(1L, 2L, 1L, 2L)
stopifnot(
    identical(gene_multi$gene, expected_genes),
    identical(gene_multi$mask, expected_masks),
    identical(gene_multi$position, expected_positions),
    identical(gene_multi$n_variants_input, expected_n_input),
    identical(lmm_multi$gene, expected_genes),
    identical(lmm_multi$mask, expected_masks),
    identical(lmm_multi$position, expected_positions),
    identical(lmm_multi$n_variants_input, expected_n_input),
    all(gene_multi$trait == 'y1'), all(lmm_multi$trait == 'y1'),
    identical(lmm_multi$position, gene_multi$position),
    isTRUE(all.equal(gene_multi$burden_beta, lmm_multi$burden_beta,
                     tolerance = 1e-9)),
    isTRUE(all.equal(gene_multi$burden_p, lmm_multi$burden_p,
                     tolerance = 1e-9)),
    isTRUE(all.equal(gene_multi$skat_p, lmm_multi$skat_p,
                     tolerance = 1e-9))
)

# End-to-end membership regression for both the baseline (pre-LMM) and LMM
# writers.  The independent fixture is one row per (Gene, mask, ID): v1 is
# reused across two genes, both masks occur, v4 would pass the mask rules but
# is excluded, and two shards split g1/g3 from g2.  The baseline expected TSV
# is intentionally one row per (gene, mask); compare it with the unique
# projection of the per-ID fixture.  The membership fields must match the full
# per-ID fixture, not just that projection.
membership_sets <- data.frame(
    ID = c('v1', 'v1', 'v2', 'v3', 'v4', 'v5'),
    Gene = c('g1', 'g2', 'g1', 'g1', 'g2', 'g3'),
    coding_mask = c('plof_high', 'plof_high', 'protein_altering',
                    'protein_altering', 'protein_altering',
                    'protein_altering'),
    set_plof_rare_wap = FALSE, set_protein_altering_rare_both = FALSE,
    stringsAsFactors = FALSE
)
membership_sets_path <- file.path(td, 'membership.sets.tsv')
data.table::fwrite(membership_sets, membership_sets_path, sep = '\t')
membership_exclude_path <- file.path(td, 'membership.exclude.tsv')
data.table::fwrite(data.frame(ID = 'v4', stringsAsFactors = FALSE),
                   membership_exclude_path, sep = '\t')
membership_fixture <- data.frame(
    Gene = c('g1', 'g1', 'g1', 'g1', 'g2', 'g2', 'g3'),
    mask = c('plof_rare_wap',
             'protein_altering_rare_both',
             'protein_altering_rare_both',
             'protein_altering_rare_both',
             'plof_rare_wap',
             'protein_altering_rare_both',
             'protein_altering_rare_both'),
    ID = c('v1', 'v1', 'v2', 'v3', 'v1', 'v1', 'v5'),
    stringsAsFactors = FALSE
)
membership_fixture_with_v4 <- rbind(
    membership_fixture,
    data.frame(Gene = 'g2', mask = 'protein_altering_rare_both', ID = 'v4',
               stringsAsFactors = FALSE)
)
stopifnot(
    nrow(membership_fixture) == 7L,
    nrow(membership_fixture_with_v4) == 8L,
    any(membership_fixture$Gene == 'g1' & membership_fixture$ID == 'v1'),
    any(membership_fixture$Gene == 'g2' & membership_fixture$ID == 'v1'),
    setequal(unique(membership_fixture$mask),
             c('plof_rare_wap', 'protein_altering_rare_both')),
    !any(membership_fixture$ID == 'v4'),
    any(membership_fixture_with_v4$ID == 'v4')
)
membership_shard_genes <- list(c('g1', 'g3'), c('g2'))
membership_total <- 0L
for (shard in 0:1) {
    membership_gene_out <- file.path(
        td, sprintf('member.gene.shard%d.results.tsv', shard))
    membership_gene_audit <- file.path(
        td, sprintf('member.gene.shard%d.audit.tsv', shard))
    membership_gene_expected <- file.path(
        td, sprintf('member.gene.shard%d.expected.tsv', shard))
    membership_lmm_out <- file.path(
        td, sprintf('member.lmm.shard%d.results.tsv', shard))
    membership_lmm_audit <- file.path(
        td, sprintf('member.lmm.shard%d.audit.tsv', shard))
    run_gene_bed(
        bed_prefix = file.path(td, 'A'),
        sets_path = membership_sets_path,
        wap_counts_path = file.path(td, 'wap.tsv'),
        wgs_counts_path = file.path(td, 'wgs.tsv'),
        phenotype_path = file.path(td, 'pheno.tsv'),
        pca_path = file.path(td, 'pca.eigenvec'),
        output_path = membership_gene_out,
        audit_path = membership_gene_audit,
        traits = 'y1', shard_index = shard, shard_count = 2L,
        expected_path = membership_gene_expected,
        exclude_path = membership_exclude_path
    )
    run_lmm_bed(
        bed_path = file.path(td, 'A.bed'),
        bim_path = file.path(td, 'A.bim'),
        fam_path = file.path(td, 'A.fam'),
        sets_path = membership_sets_path,
        wap_counts_path = file.path(td, 'wap.tsv'),
        wgs_counts_path = file.path(td, 'wgs.tsv'),
        phenotype_path = file.path(td, 'pheno.tsv'),
        pca_path = file.path(td, 'pca.eigenvec'),
        null_rds_path = file.path(td, 'abd.lmm.null.rds'),
        output_path = membership_lmm_out,
        audit_path = membership_lmm_audit,
        exclude_path = membership_exclude_path,
        exclude_sha = lmm_sha256_file(membership_exclude_path),
        panel = 'A', shard_index = shard, shard_count = 2L, traits = 'y1'
    )
    gene_audit <- data.table::fread(membership_gene_audit)
    lmm_audit <- data.table::fread(membership_lmm_audit)
    expected_shard <- membership_fixture[
        membership_fixture$Gene %in% membership_shard_genes[[shard + 1L]], ]
    expected_lines <- paste(expected_shard$Gene, expected_shard$mask,
                            expected_shard$ID, sep = '\t')
    expected_hash <- digest::digest(
        paste(sort(expected_lines, method = 'radix'), collapse = '\n'),
        algo = 'sha256', serialize = FALSE)
    expected_members <- unique(expected_shard[, c('Gene', 'mask')])
    names(expected_members) <- c('gene', 'mask')
    baseline_expected <- data.table::fread(membership_gene_expected)
    expected_keys <- sort(paste(expected_members$gene, expected_members$mask,
                                sep = '\r'))
    baseline_keys <- sort(paste(baseline_expected$gene,
                                baseline_expected$mask, sep = '\r'))
    stopifnot(
        nrow(gene_audit) == 1L, nrow(lmm_audit) == 1L,
        nrow(expected_shard) == gene_audit$membership_rows,
        nrow(expected_shard) == lmm_audit$membership_rows,
        identical(gene_audit$membership_sha256, expected_hash),
        identical(lmm_audit$membership_sha256, expected_hash),
        gene_audit$selected == 6L, lmm_audit$selected == 6L,
        gene_audit$eligible == 5L, lmm_audit$eligible == 5L,
        gene_audit$ambiguous_coding_candidates == 1L,
        lmm_audit$ambiguous_coding_candidates == 1L,
        identical(names(baseline_expected), c('gene', 'mask')),
        nrow(baseline_expected) == nrow(expected_members),
        identical(baseline_keys, expected_keys),
        !anyDuplicated(baseline_keys)
    )
    membership_total <- membership_total + nrow(expected_shard)
}
stopifnot(membership_total == nrow(membership_fixture))

# Dose-direction regression through the actual readers.  Four variants cover
# all A1/ALT orientation and count-majority combinations; A1=REF with a major
# ALT must not flip.  The references use the expected minor-allele dosage:
# raw A1 dosage where A1 is minor, and 2 - A1 dosage where A1 is major.
dose_ids <- c('ref_major', 'ref_minor', 'alt_minor', 'alt_major')
dose_bim <- data.frame(
    V1 = rep('1A', 4L), V2 = dose_ids, V3 = 0,
    V4 = seq(2000, 2300, 100), V5 = c('A', 'A', 'G', 'G'),
    V6 = c('G', 'G', 'A', 'A'), stringsAsFactors = FALSE
)
dose_af <- data.frame(
    ID = dose_ids, REF = 'A', ALT = 'G',
    ALT_CTS = c(199, 1, 1, 199), OBS_CT = rep(200, 4L),
    stringsAsFactors = FALSE
)
dose_wgs <- dose_af
dose_sets <- data.frame(
    ID = dose_ids, Gene = paste0('dg', 1:4),
    coding_mask = 'protein_altering',
    set_plof_rare_wap = FALSE, set_protein_altering_rare_both = FALSE,
    stringsAsFactors = FALSE
)
dose_selection <- lmm_select_variants(dose_sets, dose_af, dose_wgs, dose_bim)
stopifnot(
    identical(dose_selection$selected$ID, dose_ids),
    identical(dose_selection$selected$Gene, paste0('dg', 1:4)),
    identical(dose_selection$selected$flip, c(FALSE, TRUE, FALSE, TRUE)),
    dose_selection$selected$ID[1L] == 'ref_major',
    !dose_selection$selected$flip[1L]
)
dose_raw <- matrix(rep(c(0L, 1L, 2L, 1L), length.out = n * 4L),
                   nrow = n, ncol = 4L)
rownames(dose_raw) <- ids
write_bed(file.path(td, 'dose.bed'), dose_raw)
data.table::fwrite(dose_bim, file.path(td, 'dose.bim'), sep = '\t',
                   col.names = FALSE)
data.table::fwrite(fam_out, file.path(td, 'dose.fam'), sep = '\t',
                   col.names = FALSE)
data.table::fwrite(dose_sets, file.path(td, 'dose.sets.tsv'), sep = '\t')
data.table::fwrite(dose_af, file.path(td, 'dose.wap.tsv'), sep = '\t')
data.table::fwrite(dose_wgs, file.path(td, 'dose.wgs.tsv'), sep = '\t')
dose_minor <- dose_raw
dose_minor[, c(2L, 4L)] <- 2L - dose_minor[, c(2L, 4L)]
dose_gene_out <- file.path(td, 'dose.gene.results.tsv')
dose_gene_audit <- file.path(td, 'dose.gene.audit.tsv')
run_gene_bed(
    bed_prefix = file.path(td, 'dose'),
    sets_path = file.path(td, 'dose.sets.tsv'),
    wap_counts_path = file.path(td, 'dose.wap.tsv'),
    wgs_counts_path = file.path(td, 'dose.wgs.tsv'),
    phenotype_path = file.path(td, 'pheno.tsv'),
    pca_path = file.path(td, 'pca.eigenvec'),
    output_path = dose_gene_out, audit_path = dose_gene_audit,
    traits = 'y1', shard_index = 0L, shard_count = 1L,
    exclude_path = file.path(td, 'exclude.tsv')
)
dose_lmm_out <- file.path(td, 'dose.lmm.results.tsv')
dose_lmm_audit <- file.path(td, 'dose.lmm.audit.tsv')
run_lmm_bed(
    bed_path = file.path(td, 'dose.bed'),
    bim_path = file.path(td, 'dose.bim'),
    fam_path = file.path(td, 'dose.fam'),
    sets_path = file.path(td, 'dose.sets.tsv'),
    wap_counts_path = file.path(td, 'dose.wap.tsv'),
    wgs_counts_path = file.path(td, 'dose.wgs.tsv'),
    phenotype_path = file.path(td, 'pheno.tsv'),
    pca_path = file.path(td, 'pca.eigenvec'),
    null_rds_path = file.path(td, 'abd.lmm.null.rds'),
    output_path = dose_lmm_out, audit_path = dose_lmm_audit,
    exclude_path = file.path(td, 'exclude.tsv'),
    exclude_sha = lmm_sha256_file(file.path(td, 'exclude.tsv')),
    panel = 'A', shard_index = 0L, shard_count = 1L, traits = 'y1'
)
dose_gene <- data.table::fread(dose_gene_out)
dose_lmm <- data.table::fread(dose_lmm_out)
stopifnot(
    nrow(dose_gene) == 4L, nrow(dose_lmm) == 4L,
    identical(dose_gene$gene, paste0('dg', 1:4)),
    identical(dose_lmm$gene, paste0('dg', 1:4)),
    all(dose_gene$mask == 'protein_altering_rare_both'),
    all(dose_lmm$mask == 'protein_altering_rare_both')
)
for (j in seq_len(4L)) {
    dose_ref <- gene_association(dose_minor[, j, drop = FALSE], y1,
                                 X[, -1, drop = FALSE], sample_ids = ids)
    dose_gene_row <- dose_gene[gene == paste0('dg', j)]
    dose_lmm_row <- dose_lmm[gene == paste0('dg', j)]
    stopifnot(
        nrow(dose_gene_row) == 1L, nrow(dose_lmm_row) == 1L,
        dose_gene_row$n_variants_input == 1L,
        dose_lmm_row$n_variants_input == 1L,
        isTRUE(all.equal(dose_gene_row$burden_beta, dose_ref$burden_beta,
                         tolerance = 1e-9)),
        isTRUE(all.equal(dose_gene_row$burden_p, dose_ref$burden_p,
                         tolerance = 1e-9)),
        isTRUE(all.equal(dose_gene_row$skat_p, dose_ref$skat_p,
                         tolerance = 1e-9)),
        isTRUE(all.equal(dose_lmm_row$burden_beta, dose_ref$burden_beta,
                         tolerance = 1e-9)),
        isTRUE(all.equal(dose_lmm_row$burden_p, dose_ref$burden_p,
                         tolerance = 1e-9)),
        isTRUE(all.equal(dose_lmm_row$skat_p, dose_ref$skat_p,
                         tolerance = 1e-9))
    )
}
