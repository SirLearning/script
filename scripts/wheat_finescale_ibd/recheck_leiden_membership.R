#!/usr/bin/env Rscript
# Replay the pinned deterministic graph construction solely to expose LOCO IDs.
source_file <- '/data/home/tusr1/git/script/scripts/wheat_finescale_ibd/leiden_six_window.R'
recheck_file <- '/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion/ibd/six_window_release_v1/leiden_loco_membership_recheck.tsv'
if (file.exists(recheck_file)) stop('Fresh output required')
txt <- paste(readLines(source_file, warn=FALSE),collapse='\n')
txt <- sub('if \\(any\\(file.exists\\(outputs\\)\\)\\) stop\\(\'Fresh outputs required\'\\)', '', txt)
txt <- sub('# Recompute equal-SG weights', 'recheck_rows <- list(); recheck_n <- 0L\n# Recompute equal-SG weights', txt, fixed=TRUE)
needle <- 'x <- make_graph(frame,.05); part <- partition(x$graph,seed,res)'
replacement <- paste0(needle, '\n    recheck_n <- recheck_n + 1L; recheck_rows[[recheck_n]] <- data.frame(omitted_window=omitted,resolution=res,seed=seed,sample=ids,community=part$membership)')
if (!grepl(needle,txt,fixed=TRUE)) stop('Expected source changed')
txt <- sub(needle,replacement,txt,fixed=TRUE)
txt <- strsplit(txt,'# Metadata is joined',fixed=TRUE)[[1]][1]
eval(parse(text=txt))
if (length(recheck_rows)!=36L) stop('Missing partitions')
write.table(do.call(rbind,recheck_rows),recheck_file,sep='\t',row.names=FALSE,quote=FALSE,na='NA')
