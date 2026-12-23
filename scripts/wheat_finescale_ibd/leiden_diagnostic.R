#!/usr/bin/env Rscript
# Descriptive candidate-sharing graphs; no genetic ancestry interpretation.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: leiden_diagnostic.R PAIRWISE.tsv PANEL.tsv OUTPUT_DIR")
suppressPackageStartupMessages(library(igraph))
pair <- read.delim(args[1], stringsAsFactors = FALSE, check.names = FALSE)
panel <- read.delim(args[2], stringsAsFactors = FALSE, check.names = FALSE)
ids <- sort(panel$sample)
if (length(ids) != 32 || anyDuplicated(ids)) stop("Expected 32 unique samples")
out1 <- file.path(args[3], "leiden_membership.tsv")
out2 <- file.path(args[3], "leiden_summary.tsv")
if (file.exists(out1) || file.exists(out2)) stop("Output exists")
members <- list(); summaries <- list(); counter <- 0L
for (chr in paste0("chr1", c("A", "B", "D"))) for (method in c("hapibd", "ibdseq")) {
  x <- pair[pair$chromosome == chr & pair$method == method, ]
  if (nrow(x) != choose(32, 2) || anyDuplicated(paste(x$IID1, x$IID2))) stop("Invalid pair inventory")
  for (cut in c(1, 1000000)) {
    # Drop the entire pair when a candidate interval touches a >2 cM map step.
    e <- x[x$union_bp >= cut & !as.logical(x$touches_step_gt_2cm), c("IID1", "IID2", "union_bp")]
    g <- graph_from_data_frame(e, directed = FALSE, vertices = data.frame(name = ids))
    degree_values <- degree(g)
    for (resolution in c(0.5, 1, 2)) for (seed in c(4101, 4102)) {
      set.seed(seed)
      membership_values <- rep(NA_integer_, length(ids))
      if (ecount(g) > 0) {
        fit <- cluster_leiden(g, objective_function = "modularity", weights = E(g)$union_bp,
                              resolution = resolution, n_iterations = 2)
        membership_values <- as.integer(membership(fit))
        membership_values[degree_values == 0] <- NA_integer_
      }
      counter <- counter + 1L
      members[[counter]] <- data.frame(chromosome = chr, method = method, min_union_bp = cut,
                                       resolution = resolution, seed = seed, sample = ids,
                                       degree = as.integer(degree_values), community = membership_values)
      summaries[[counter]] <- data.frame(chromosome = chr, method = method, min_union_bp = cut,
                                         resolution = resolution, seed = seed, edges = ecount(g),
                                         isolates = sum(degree_values == 0),
                                         nonisolated_communities = length(unique(na.omit(membership_values))))
    }
  }
}
write.table(do.call(rbind, members), out1, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
write.table(do.call(rbind, summaries), out2, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
