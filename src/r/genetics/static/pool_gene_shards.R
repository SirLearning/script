# Pool independently validated A/B/D gene-test families.
pool_gene_shards <- function(result_paths, summary_paths, output_dir, shard_count) {
    panels <- c('A','B','D')
    expected <- unlist(lapply(panels, function(p) sprintf('%s.shard%d.results.tsv',p,0:(shard_count-1L))))
    if (length(result_paths)!=length(expected) || !setequal(basename(result_paths),expected)) stop('Incomplete shard inventory')
    if (length(summary_paths)!=3L || !setequal(basename(summary_paths),paste0(panels,'.summary.tsv'))) stop('Incomplete summary inventory')
    cols <- c('gene','chrom','position','mask','trait','n_samples','n_variants_tested','n_carriers','burden_beta','burden_zero_beta','burden_p','burden_zero_p','skat_p','skat_method','status')
    dat <- data.table::rbindlist(lapply(result_paths, function(p) data.table::fread(p,select=cols)),use.names=TRUE)
    individual_sums <- lapply(summary_paths,data.table::fread)
    if (any(vapply(individual_sums, function(x) nrow(x)!=21L*2L*4L || anyDuplicated(x,by=c('trait','mask','method'))>0L, logical(1)))) stop('Invalid panel summary')
    sums <- data.table::rbindlist(individual_sums,use.names=TRUE)
    if (anyDuplicated(dat,by=c('gene','mask','trait'))) stop('Duplicate gene family rows')
    valid_chrom <- as.vector(outer(1:7,panels,function(n,p) paste0('chr',n,p)))
    if (!setequal(unique(dat$chrom),valid_chrom)) stop('Wrong chromosome inventory')
    families <- unique(sums[,.(trait,mask,method)])
    traits <- paste0(c('DTA','DTH','DTM','DTSG','FE_Ct_1Plnt','IE_Ct_1Plnt','TN_Ct_1Plnt','FLeafLLng_M_cm','FLeafLWid_M_cm','GW_M_g1000grn','I_SplN_Ct_MSpk','MSpkGW_M_g1000grn','MSpkL_M_cm','MSpkW_M_g','PH_M_cm','PW_M_g','SLUE_M_cm','S_SpkN_Ct_SP','TAwnL_M_cmMSpk','T_SpkN_Ct_SP','T_SplN_Ct_MSpk'),'_mean')
    if (nrow(families)!=21L*2L*4L || !setequal(families$trait,traits) || !setequal(families$mask,c('plof_rare_wap','protein_altering_rare_both')) || !setequal(families$method,c('burden','burden_zero_sensitivity','skat_strict','skat_with_fallback'))) stop('Incomplete summary families')
    combined <- sums[,.(expected=sum(expected),finite_tests=sum(finite_tests)),by=.(trait,mask,method)]
    if (any(table(sums$trait,sums$mask,sums$method)!=3L)) stop('Missing panel family')
    rows <- list(); tops <- list(); k <- 0L
    for (i in seq_len(nrow(combined))) {
        family <- combined[i]; trait_key <- family$trait; mask_key <- family$mask; method_key <- family$method
        part <- dat[dat$trait==trait_key & dat$mask==mask_key,]
        if (nrow(part)!=family$expected) stop('Family row count differs from validation')
        ok <- switch(method_key,burden=is.finite(part$burden_p),burden_zero_sensitivity=is.finite(part$burden_zero_p),skat_strict=part$status=='ok',skat_with_fallback=part$status %in% c('ok','skat_liu_fallback'),stop('Unknown method'))
        p <- switch(method_key,burden=part$burden_p,burden_zero_sensitivity=part$burden_zero_p,part$skat_p)
        if (anyNA(ok) || any(!is.finite(p[ok]) | p[ok]<0 | p[ok]>1) || sum(ok)!=family$finite_tests) stop('Invalid pooled p values or count')
        p <- p[ok]; chosen <- part[ok,]; n <- length(p)
        if (!n) stop('Empty pooled family')
        k <- k+1L
        rows[[k]] <- data.frame(trait=trait_key,mask=mask_key,method=method_key,expected=nrow(part),finite_tests=n,nominal=sum(p<0.05),bonferroni_threshold=0.05/n,bonferroni=sum(p<0.05/n),lambda=median(qchisq(pmax(p,.Machine$double.xmin),1,lower.tail=FALSE))/qchisq(0.5,1),n_samples_min=min(chosen$n_samples),n_samples_max=max(chosen$n_samples))
        ord <- head(order(p),10L)
        effect <- if (method_key=='burden') chosen$burden_beta else if (method_key=='burden_zero_sensitivity') chosen$burden_zero_beta else rep(NA_real_,nrow(chosen))
        tops[[k]] <- data.frame(trait=trait_key,mask=mask_key,method=method_key,rank=seq_along(ord),chosen[ord,.(gene,chrom,position,n_samples,n_variants_tested,n_carriers,skat_method,status)],effect=effect[ord],p=p[ord])
    }
    outputs <- file.path(output_dir,c('abd.pooled.summary.tsv','abd.pooled.top10.tsv','abd.pooled.status.tsv'))
    if (any(file.exists(outputs))) stop('Refusing existing output files')
    if (!dir.exists(output_dir)) dir.create(output_dir,recursive=TRUE)
    data.table::fwrite(data.table::rbindlist(rows),file.path(output_dir,'abd.pooled.summary.tsv'),sep='\t',na='NA')
    data.table::fwrite(data.table::rbindlist(tops),file.path(output_dir,'abd.pooled.top10.tsv'),sep='\t',na='NA')
    data.table::fwrite(dat[, .N, by=.(trait,mask,status)],file.path(output_dir,'abd.pooled.status.tsv'),sep='\t')
}
