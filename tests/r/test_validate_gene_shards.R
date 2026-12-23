source('src/r/genetics/static/validate_gene_shards.R')
library(data.table)
tmp <- tempfile('gene-validator-')
dir.create(tmp)
path <- function(name) file.path(tmp,name)
write <- function(x,name) fwrite(x,path(name),sep='\t',na='NA')
traits <- paste0(c('DTA','DTH','DTM','DTSG','FE_Ct_1Plnt','IE_Ct_1Plnt','TN_Ct_1Plnt','FLeafLLng_M_cm','FLeafLWid_M_cm','GW_M_g1000grn','I_SplN_Ct_MSpk','MSpkGW_M_g1000grn','MSpkL_M_cm','MSpkW_M_g','PH_M_cm','PW_M_g','SLUE_M_cm','S_SpkN_Ct_SP','TAwnL_M_cmMSpk','T_SpkN_Ct_SP','T_SplN_Ct_MSpk'),'_mean')
ids <- paste0('s',1:20)
pheno <- data.table(IID=ids)
for (trait in traits) pheno[, (trait) := seq_along(ids)]
pcs <- data.table('#IID'=ids)
for (i in 1:10) pcs[, (paste0('PC',i)) := seq_along(ids)*i]
sets <- data.table(ID=c('v1','v2'),Gene=c('g1','g2'),coding_mask=c('plof_high','protein_altering'))
counts <- data.table(ID=c('v1','v2'),ALT_CTS=c(1,1),OBS_CT=c(200,200))
expected <- data.table(gene=c('g1','g1','g2'),mask=c('plof_rare_wap','protein_altering_rare_both','protein_altering_rare_both'))
result <- expected[rep(seq_len(.N),each=length(traits))]
result[, trait := rep(traits,times=nrow(expected))]
result[, `:=`(n_samples=20L,n_variants_input=1L,n_variants_tested=1L,
              burden_p=ifelse(trait==traits[1] & mask=='plof_rare_wap',0.001,0.5),
              burden_zero_p=0.5,skat_p=0.5,skat_converged=TRUE,
              skat_method='single_variant_liu',status='ok',error='')]
write(pheno,'pheno.tsv'); write(pcs,'pcs.tsv'); write(sets,'sets.tsv')
write(counts,'wap.tsv'); write(counts,'wgs.tsv'); write(expected,'expected.tsv'); write(result,'result.tsv')
membership <- c('g1\tplof_rare_wap\tv1','g1\tprotein_altering_rare_both\tv1','g2\tprotein_altering_rare_both\tv2')
hash <- digest::digest(paste(sort(membership,method='radix'),collapse='\n'),algo='sha256',serialize=FALSE)
write(data.table(shard_index=0L,shard_count=1L,membership_rows=3L,membership_sha256=hash),'audit.tsv')
fwrite(data.table(V1=0,V2=ids,V3=0,V4=0,V5=0,V6=-9),path('samples.fam'),sep='\t',col.names=FALSE)
validate_gene_shards(path('result.tsv'),path('expected.tsv'),path('sets.tsv'),path('wap.tsv'),path('wgs.tsv'),
                     path('samples.fam'),path('pheno.tsv'),path('pcs.tsv'),path('summary.tsv'),path('status.tsv'),audit_files=path('audit.tsv'))
summary <- fread(path('summary.tsv'))
first <- summary[trait==traits[1] & mask=='plof_rare_wap' & method=='burden']
other <- summary[trait==traits[2] & mask=='plof_rare_wap' & method=='burden']
protein <- summary[trait==traits[1] & mask=='protein_altering_rare_both' & method=='burden']
stopifnot(nrow(first)==1L, first$finite_tests==1L, first$nominal==1L,
          other$nominal==0L, protein$finite_tests==2L, protein$nominal==0L)
result[1, skat_p := NA_real_]
write(result,'invalid.tsv')
rejected <- tryCatch({
    validate_gene_shards(path('invalid.tsv'),path('expected.tsv'),path('sets.tsv'),path('wap.tsv'),path('wgs.tsv'),
                         path('samples.fam'),path('pheno.tsv'),path('pcs.tsv'),path('invalid_summary.tsv'),path('invalid_status.tsv'))
    FALSE
}, error=function(e) TRUE)
stopifnot(rejected)
write(data.table(shard_index=0L,shard_count=1L,membership_rows=3L,membership_sha256='incorrect'),'bad_audit.tsv')
bad_membership <- tryCatch({
    validate_gene_shards(path('result.tsv'),path('expected.tsv'),path('sets.tsv'),path('wap.tsv'),path('wgs.tsv'),
                         path('samples.fam'),path('pheno.tsv'),path('pcs.tsv'),path('bad_summary.tsv'),path('bad_status.tsv'),audit_files=path('bad_audit.tsv'))
    FALSE
}, error=function(e) TRUE)
stopifnot(bad_membership)
