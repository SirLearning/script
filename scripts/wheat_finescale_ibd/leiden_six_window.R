#!/usr/bin/env Rscript
# Descriptive weighted graphs only; geographic labels never determine edges.
suppressPackageStartupMessages(library(igraph))
suppressPackageStartupMessages(library(jsonlite))
run <- '/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion'
out <- file.path(run, 'ibd/six_window_release_v1')
plan_path <- file.path(out, 'leiden_preregistration.json')
hash <- function(path) strsplit(system2('sha256sum', shQuote(path), stdout=TRUE), ' ')[[1]][1]
if (hash(plan_path) != 'b4c1743aa2027225e87a8115d18ebbb2b7bde6d14127162beb5dd31ec9d560c9') stop('Preregistration hash mismatch')
plan <- fromJSON(plan_path, simplifyVector=TRUE)
for (path in names(plan$input_sha256)) if (hash(path) != plan$input_sha256[[path]]) stop(paste('Input changed:',path))
outputs <- file.path(out, c('leiden_membership_v2.tsv','leiden_summary_v2.tsv','leiden_loco_v2.tsv','leiden_composition_v2.tsv'))
if (any(file.exists(outputs))) stop('Fresh outputs required')
roster <- read.delim(file.path(run,'design_v2/roster.tsv'), stringsAsFactors=FALSE, check.names=FALSE)
ids <- sort(roster$sample)
if (length(ids)!=129 || anyDuplicated(ids)) stop('Invalid sample roster')
base <- read.delim(file.path(out,'pair_scope.tsv'), stringsAsFactors=FALSE, check.names=FALSE, na.strings='NA')
base <- base[base$scope=='ABD',]
if (nrow(base)!=choose(129,2) || anyDuplicated(paste(base$sample1,base$sample2))) stop('Invalid pair set')
win <- read.delim(file.path(out,'window_pairs.tsv'), stringsAsFactors=FALSE, check.names=FALSE, na.strings='NA')
if (nrow(win)!=6*choose(129,2)) stop('Invalid window pairs')
windows <- c('chr1A','chr3A','chr1B','chr3B','chr1D','chr3D')
if (!setequal(unique(win$chromosome),windows)) stop('Invalid windows')
key <- function(a,b) paste(a,b,sep='\037')
graphs <- list(); memberships <- list(); summaries <- list(); compositions <- list(); counter <- 0L
make_graph <- function(frame, threshold) {
  valid <- frame[frame$status=='assessed' & !is.na(frame$equal_sg_fraction),]
  edges <- valid[valid$equal_sg_fraction>=threshold,c('sample1','sample2','equal_sg_fraction')]
  graph <- graph_from_data_frame(edges,directed=FALSE,vertices=data.frame(name=ids))
  assessed <- unique(c(valid$sample1,valid$sample2))
  list(graph=graph, valid=nrow(valid), unassessed=nrow(frame)-nrow(valid), no_partner=sum(!(ids %in% assessed)),
       edges=sort(key(edges$sample1,edges$sample2)))
}
partition <- function(g,seed,resolution) {
  set.seed(seed); deg <- degree(g)
  values <- rep(NA_integer_,length(ids))
  if (ecount(g)>0) {
    obj <- cluster_leiden(g,objective_function='modularity',weights=E(g)$equal_sg_fraction,resolution=resolution,n_iterations=2)
    values <- as.integer(membership(obj)); values[deg==0] <- NA_integer_
  }
  list(membership=values,degree=as.integer(deg))
}
for (cut in plan$thresholds) for (res in plan$resolutions) for (seed in plan$seeds) {
  x <- make_graph(base,cut); part <- partition(x$graph,seed,res)
  tag <- paste(cut,res,seed,sep='|'); graphs[[tag]] <- x; memberships[[tag]] <- part
  counter <- counter+1L
  summaries[[counter]] <- data.frame(threshold=cut,resolution=res,seed=seed,assessed_pairs=x$valid,
                                     unassessed_pairs=x$unassessed,edges=ecount(x$graph),
                                     assessed_isolates=sum(part$degree==0)-x$no_partner,nodes_no_assessed_partner=x$no_partner,
                                     communities=length(unique(na.omit(part$membership))))
  memberships[[tag]]$rows <- data.frame(threshold=cut,resolution=res,seed=seed,sample=ids,degree=part$degree,community=part$membership)
}
# Recompute equal-SG weights after removing a window; no unassessed pair becomes zero.
build_loco <- function(omit) {
  d <- win[win$chromosome!=omit,]
  d$pair_key <- key(d$sample1,d$sample2)
  chunks <- split(d,d$pair_key)
  if (length(chunks)!=choose(129,2)) stop('LOCO missing pairs')
  rows <- lapply(chunks,function(z) {
    eligible <- all(as.character(z$eligible) %in% c('TRUE','True')) && !anyNA(z$candidate_fraction) && nrow(z)==5 && all(c('A','B','D') %in% substring(z$chromosome,nchar(z$chromosome)))
    value <- NA_real_
    if (eligible) value <- mean(vapply(c('A','B','D'),function(sg) mean(z$candidate_fraction[substring(z$chromosome,nchar(z$chromosome))==sg]),numeric(1)))
    data.frame(sample1=z$sample1[1],sample2=z$sample2[1],status=if(eligible)'assessed' else 'unassessed',equal_sg_fraction=value)
  })
  do.call(rbind,rows)
}
loco <- list(); lcount <- 0L
for (omitted in windows) {
  frame <- build_loco(omitted)
  for (res in plan$resolutions) for (seed in plan$seeds) {
    x <- make_graph(frame,.05); part <- partition(x$graph,seed,res)
    ref <- graphs[[paste(.05,res,seed,sep='|')]]; refpart <- memberships[[paste(.05,res,seed,sep='|')]]
    overlap <- base::intersect(ref$edges,x$edges); together <- base::union(ref$edges,x$edges)
    eligible <- !is.na(refpart$membership) & !is.na(part$membership)
    ari <- if(sum(eligible)>=2) compare(refpart$membership[eligible],part$membership[eligible],method='adjusted.rand') else NA_real_
    lcount<-lcount+1L
    loco[[lcount]]<-data.frame(omitted_window=omitted,resolution=res,seed=seed,edges=ecount(x$graph),
                               edge_intersection=length(overlap),edge_union=length(together),
                               edge_jaccard=if(length(together))length(overlap)/length(together) else NA_real_,
                               common_nonisolates=sum(eligible),adjusted_rand=ari)
  }
}
# Metadata is joined only after every graph/partition is calculated.
member_rows <- do.call(rbind,lapply(memberships,function(x)x$rows))
joined <- merge(member_rows,roster[,c('sample','type','area','study','role')],by='sample',all.x=TRUE,sort=FALSE)
if (anyNA(joined$type) || nrow(joined)!=18*129) stop('Metadata join failed')
joined$community_label <- ifelse(is.na(joined$community),'isolated_or_unassessed',as.character(joined$community))
for (field in c('type','area','study','role')) {
  z<-joined[,c('threshold','resolution','seed','community_label',field)]
  names(z)[5]<-'label'
  z$dimension<-field
  compositions[[field]]<-aggregate(rep(1,nrow(z)),z,FUN=sum,drop=FALSE)
}
write.table(member_rows,outputs[1],sep='\t',row.names=FALSE,quote=FALSE,na='NA')
write.table(do.call(rbind,summaries),outputs[2],sep='\t',row.names=FALSE,quote=FALSE,na='NA')
write.table(do.call(rbind,loco),outputs[3],sep='\t',row.names=FALSE,quote=FALSE,na='NA')
comp<-do.call(rbind,compositions); names(comp)[ncol(comp)]<-'n'; comp<-comp[comp$n>0,]
write.table(comp,outputs[4],sep='\t',row.names=FALSE,quote=FALSE,na='NA')
cat('18 base partitions; 36 LOCO partitions; metadata joined after graph calculation\n')
