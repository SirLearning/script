# Validate all gene/mask/trait rows against independently reconstructed exact-count masks.

validate_gene_shards <- function(result_files, expected_files, sets_path, wap_path, wgs_path,
                                 fam_path, phenotype_path, pca_path, summary_path, status_path, exclude_path=NULL,
                                 audit_files=NULL) {
    requireNamespace('data.table')
    data.table::setDTthreads(1L)
    dt <- data.table::fread
    if (!length(result_files) || length(result_files) != length(expected_files)) stop('Missing shard outputs')
    results <- data.table::rbindlist(lapply(result_files, dt), fill=TRUE)
    expected <- data.table::rbindlist(lapply(expected_files, dt), fill=TRUE)
    required <- c('gene','mask','trait','n_samples','n_variants_input','n_variants_tested','burden_p','burden_zero_p','skat_p','skat_converged','skat_method','status','error')
    if (!all(required %in% names(results)) || !all(c('gene','mask') %in% names(expected))) stop('Missing output columns')
    if (anyDuplicated(expected, by=c('gene','mask')) || anyDuplicated(results, by=c('gene','mask','trait'))) stop('Duplicate gene/mask/trait output')
    sets <- dt(sets_path, select=c('ID','Gene','coding_mask'))
    wap <- dt(wap_path, select=c('ID','ALT_CTS','OBS_CT'))
    wgs <- dt(wgs_path, select=c('ID','ALT_CTS','OBS_CT'))
    if (anyDuplicated(sets$ID) || anyDuplicated(wap$ID) || anyDuplicated(wgs$ID)) stop('Duplicate mask input IDs')
    sets <- sets[sets$coding_mask %in% c('plof_high','mis_consensus','mis_severe','protein_altering'), ]
    wi <- match(sets$ID, wap$ID); gi <- match(sets$ID, wgs$ID)
    if (anyNA(wi) || anyNA(gi)) stop('Missing count inputs')
    wa <- as.numeric(wap$ALT_CTS[wi]); wn <- as.numeric(wap$OBS_CT[wi])
    ga <- as.numeric(wgs$ALT_CTS[gi]); gn <- as.numeric(wgs$OBS_CT[gi])
    if (any(!is.finite(wa) | !is.finite(wn) | !is.finite(ga) | !is.finite(gn)) ||
        any(wa < 0 | wa > wn | ga < 0 | ga > gn)) stop('Invalid allele counts')
    wmac <- pmin(wa,wn-wa); gmac <- pmin(ga,gn-ga)
    rare <- wn > 0 & wmac > 0 & 100*wmac < wn
    gene_ok <- !is.na(sets$Gene) & !sets$Gene %in% c('', '-', '.')
    excluded_ids <- if (is.null(exclude_path)) character() else unique(as.character(dt(exclude_path, select='ID')$ID))
    gene_ok <- gene_ok & !(sets$ID %in% excluded_ids)
    p <- unique(data.table::data.table(gene=sets$Gene[gene_ok & rare & sets$coding_mask=='plof_high'], mask='plof_rare_wap'))
    q <- unique(data.table::data.table(gene=sets$Gene[gene_ok & rare & gn>0 & 100*gmac<gn], mask='protein_altering_rare_both'))
    independent <- data.table::rbindlist(list(p,q))
    key <- function(tab) paste(tab$gene,tab$mask,sep='\r')
    if (!setequal(key(expected),key(independent)) || nrow(expected) != nrow(independent)) stop('Shard membership differs from independent masks')
    if (!is.null(audit_files)) {
        requireNamespace('digest')
        audits <- data.table::rbindlist(lapply(audit_files, dt), fill=TRUE)
        if (!all(c('shard_index','shard_count','membership_rows','membership_sha256') %in% names(audits)) ||
            nrow(audits) != length(audit_files) || anyDuplicated(audits$shard_index) ||
            !setequal(audits$shard_index, seq_len(length(audit_files))-1L) ||
            any(audits$shard_count != length(audit_files))) stop('Invalid membership shard audits')
        genes <- sort(unique(independent$gene))
        p_mask <- gene_ok & rare & sets$coding_mask=='plof_high'
        q_mask <- gene_ok & rare & gn>0 & 100*gmac<gn
        for (i in seq_len(nrow(audits))) {
            shard_genes <- genes[(seq_along(genes)-1L) %% length(audit_files) == audits$shard_index[i]]
            ip <- p_mask & sets$Gene %in% shard_genes
            iq <- q_mask & sets$Gene %in% shard_genes
            lines <- c(paste(sets$Gene[ip], 'plof_rare_wap', sets$ID[ip], sep='\t'),
                       paste(sets$Gene[iq], 'protein_altering_rare_both', sets$ID[iq], sep='\t'))
            hash <- digest::digest(paste(sort(lines, method='radix'),collapse='\n'),algo='sha256',serialize=FALSE)
            if (length(lines) != audits$membership_rows[i] || hash != audits$membership_sha256[i]) stop('Per-variant membership checksum mismatch')
        }
    }
    pheno <- dt(phenotype_path, na.strings=c('NA',''))
    fam <- dt(fam_path, header=FALSE)
    pcs <- dt(pca_path)
    traits <- paste0(c('DTA','DTH','DTM','DTSG','FE_Ct_1Plnt','IE_Ct_1Plnt','TN_Ct_1Plnt','FLeafLLng_M_cm','FLeafLWid_M_cm','GW_M_g1000grn','I_SplN_Ct_MSpk','MSpkGW_M_g1000grn','MSpkL_M_cm','MSpkW_M_g','PH_M_cm','PW_M_g','SLUE_M_cm','S_SpkN_Ct_SP','TAwnL_M_cmMSpk','T_SpkN_Ct_SP','T_SplN_Ct_MSpk'),'_mean')
    pc_names <- paste0('PC',1:10)
    if (!setequal(names(pheno),c('IID',traits)) || anyDuplicated(names(pheno)) ||
        !setequal(names(pcs),c('#IID',pc_names)) || anyDuplicated(names(pcs)) ||
        anyDuplicated(pheno$IID) || anyDuplicated(fam$V2) || anyDuplicated(pcs[['#IID']])) stop('Invalid sample, trait, or PCA schema')
    ids <- as.character(fam$V2)
    if (!setequal(ids, as.character(pcs[['#IID']]))) stop('PCA and BED sample sets differ')
    pc_matrix <- as.matrix(pcs[match(ids,pcs[['#IID']]), ..pc_names]); storage.mode(pc_matrix) <- 'double'
    pc_complete <- rowSums(!is.finite(pc_matrix)) == 0L
    if (!all(pc_complete)) stop('Nonfinite PCA values')
    if (!setequal(unique(results$trait),traits)) stop('Missing or unexpected traits')
    if (nrow(results) != nrow(expected)*length(traits) || !setequal(key(results),key(expected))) stop('Incomplete gene/mask/trait coverage')
    result_key <- paste(results$gene,results$mask,results$trait,sep='\r')
    expected_key <- as.vector(outer(key(expected), traits, paste, sep='\r'))
    if (!setequal(result_key,expected_key)) stop('A gene/mask/trait combination is missing')
    n_expected <- vapply(traits, function(trait) sum(pc_complete & is.finite(as.numeric(pheno[[trait]][match(ids,pheno$IID)]))), integer(1))
    applicable <- !results$status %in% c('null_invalid','test_error')
    if (any(is.na(results$n_samples[applicable])) || any(results$n_samples[applicable] != n_expected[match(results$trait[applicable],traits)])) stop('Trait sample count mismatch')
    allowed <- c('ok','skat_liu_fallback','skat_warning','skat_invalid','skat_nonconverged','test_error','null_invalid','no_polymorphic_variants','burden_singular')
    if (anyNA(results$status) || any(!results$status %in% allowed)) stop('Unknown result status')
    valid_p <- function(x) is.finite(x) & x >= 0 & x <= 1
    for (column in c('burden_p','burden_zero_p','skat_p')) {
        value <- results[[column]]
        if (any(!is.na(value) & !valid_p(value))) stop('Out-of-range or nonfinite reported p-value')
    }
    ok <- results$status == 'ok'; fallback <- results$status == 'skat_liu_fallback'
    if (any(!valid_p(results$burden_p[ok | fallback])) || any(!valid_p(results$skat_p[ok | fallback])) ||
        any(is.na(results$skat_converged[ok | fallback])) || any(!results$skat_converged[ok]) ||
        any(results$skat_converged[fallback]) || any(results$skat_method[fallback] != 'liu_mod_fallback') ||
        any(!results$skat_method[ok] %in% c('davies','single_variant_liu'))) stop('Success status contradicts p-value or convergence')
    checked <- !(results$status %in% c('null_invalid','test_error'))
    if (any(is.na(results$n_variants_input[checked])) || any(is.na(results$n_variants_tested[checked])) ||
        any(results$n_variants_tested[checked] < 0 | results$n_variants_tested[checked] > results$n_variants_input[checked]) ||
        any(results$n_variants_tested[ok | fallback] < 1)) stop('Invalid marker counts')
    if (any(results$status %in% c('test_error','null_invalid') & (is.na(results$error) | results$error==''))) stop('Unexplained failed test')
    if (file.exists(summary_path) || file.exists(status_path)) stop('Refusing to overwrite validation outputs')
    status <- results[, .N, by=.(trait,mask,status)]
    data.table::fwrite(status,status_path,sep='\t')
    summarize <- function(p) {
        p <- as.numeric(p)
        p <- p[is.finite(p) & p >= 0 & p <= 1]
        n <- length(p)
        c(n=n, nominal=sum(p<0.05), bonferroni=if(n) sum(p<0.05/n) else 0,
          lambda=if(n) median(qchisq(pmax(p,.Machine$double.xmin),1,lower.tail=FALSE))/qchisq(0.5,1) else NA_real_)
    }
    rows <- list()
    for (trait_key in traits) for (mask_key in unique(expected$mask)) {
        take <- results$trait == trait_key & results$mask == mask_key
        part <- results[take, ]
        expected_n <- sum(expected$mask == mask_key)
        if (nrow(part) != expected_n) stop('Incomplete trait/mask group')
        for (method in c('burden','burden_zero_sensitivity','skat_strict','skat_with_fallback')) {
            valid <- if (method=='burden') is.finite(part$burden_p) else if (method=='burden_zero_sensitivity') is.finite(part$burden_zero_p) else if (method=='skat_strict') part$status=='ok' & part$skat_converged %in% TRUE else part$status %in% c('ok','skat_liu_fallback')
            pvals <- if (method=='burden') part$burden_p[valid] else if (method=='burden_zero_sensitivity') part$burden_zero_p[valid] else part$skat_p[valid]
            s <- summarize(pvals)
            rows[[length(rows)+1L]] <- data.frame(trait=trait_key,mask=mask_key,method=method,samples=n_expected[match(trait_key,traits)],expected=nrow(part),
                finite_tests=unname(s['n']),nominal=unname(s['nominal']),bonferroni=unname(s['bonferroni']),lambda=unname(s['lambda']))
        }
    }
    summary <- data.table::rbindlist(rows)
    data.table::fwrite(summary,summary_path,sep='\t',na='NA')
    invisible(summary)
}
