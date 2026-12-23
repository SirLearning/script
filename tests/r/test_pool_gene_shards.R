library(data.table)
source('src/r/genetics/static/pool_gene_shards.R')
tmp <- tempfile(); dir.create(tmp)
traits <- paste0(c('DTA','DTH','DTM','DTSG','FE_Ct_1Plnt','IE_Ct_1Plnt','TN_Ct_1Plnt','FLeafLLng_M_cm','FLeafLWid_M_cm','GW_M_g1000grn','I_SplN_Ct_MSpk','MSpkGW_M_g1000grn','MSpkL_M_cm','MSpkW_M_g','PH_M_cm','PW_M_g','SLUE_M_cm','S_SpkN_Ct_SP','TAwnL_M_cmMSpk','T_SpkN_Ct_SP','T_SplN_Ct_MSpk'),'_mean')
masks <- c('plof_rare_wap','protein_altering_rare_both')
methods <- c('burden','burden_zero_sensitivity','skat_strict','skat_with_fallback')
results <- summaries <- character()
for (panel in c('A','B','D')) {
  d <- as.data.table(expand.grid(trait=traits,mask=masks,chrom=paste0('chr',1:7,panel)))
  d[, `:=`(gene=paste0('gene_',chrom),position=1,n_samples=100,n_variants_tested=2,n_carriers=10,burden_beta=1,burden_zero_beta=2,burden_p=ifelse(mask==masks[1],0.001,0.2),burden_zero_p=0.3,skat_p=0.4,skat_method='davies',status='ok')]
  d[chrom==paste0('chr1',panel), `:=`(status='skat_liu_fallback',skat_method='liu_mod_fallback')]
  d[chrom==paste0('chr2',panel), `:=`(status='no_polymorphic_variants',burden_p=NA_real_,burden_zero_p=NA_real_,skat_p=NA_real_)]
  path <- file.path(tmp,paste0(panel,'.shard0.results.tsv')); fwrite(d,path,sep='\t'); results <- c(results,path)
  s <- as.data.table(expand.grid(trait=traits,mask=masks,method=methods)); s[, `:=`(expected=7,finite_tests=ifelse(method=='skat_strict',5,6))]
  path <- file.path(tmp,paste0(panel,'.summary.tsv')); fwrite(s,path,sep='\t'); summaries <- c(summaries,path)
}
out <- file.path(tmp,'out'); pool_gene_shards(results,summaries,out,1L)
summary <- fread(file.path(out,'abd.pooled.summary.tsv'))
stopifnot(nrow(summary)==168L,all(summary[method=='skat_strict',finite_tests]==15L),all(summary[method!='skat_strict',finite_tests]==18L),all(abs(summary[method=='burden',bonferroni_threshold]-0.05/18)<1e-15),summary[trait=='DTA_mean' & mask==masks[1] & method=='burden',bonferroni]==18L,summary[trait=='DTA_mean' & mask==masks[2] & method=='burden',bonferroni]==0L)
top <- fread(file.path(out,'abd.pooled.top10.tsv')); stopifnot(all(top[method=='burden',effect]==1),all(top[method=='burden_zero_sensitivity',effect]==2),all(is.na(top[method %in% c('skat_strict','skat_with_fallback'),effect])))
stopifnot(inherits(try(pool_gene_shards(results[-1],summaries,file.path(tmp,'bad'),1L),silent=TRUE),'try-error'))
cat('pooled summary fixture passed\n')
