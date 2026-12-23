#!/usr/bin/env Rscript

# Leiden primary/sensitivity stage for the LR1964 SG networks.
# Inputs are produced by lr1964_ibd_network.py.  This script only reads those
# files and writes new output files; it never edits an existing artifact.

suppressPackageStartupMessages(library(igraph))

NEAR_EQUIVALENT_ARI <- 0.9999
PRIMARY_SEEDS <- 4101:4110
PRIMARY_THRESHOLD <- 0.01
PRIMARY_RESOLUTION <- 1
NEAR_TIE_TOL <- 1e-12
LEIDEN_N_ITERATIONS <- 2
EXPECTED_NODES <- 1964L

REQUIRED_CONFIG <- c(
  "run_id", "mode", "threshold", "resolution", "seed", "primary", "edge_file"
)
REQUIRED_NODES <- c(
  "sample", "raw_total_cm", "strict_total_cm", "raw_positive_degree",
  "strict_positive_degree", "raw_positive_isolated", "strict_positive_isolated"
)
REQUIRED_EDGES <- c("sample1", "sample2", "weight_cm", "sharing_fraction")


stopf <- function(...) {
  stop(sprintf(...), call. = FALSE)
}


absolute_path <- function(path, label) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    stopf("%s path is missing", label)
  }
  if (!startsWith(path, "/")) {
    stopf("%s path must be absolute: %s", label, path)
  }
  if (nzchar(Sys.readlink(path))) {
    stopf("%s path is a link: %s", label, path)
  }
  if (file.exists(path) || dir.exists(path)) {
    resolved <- normalizePath(path, winslash = "/", mustWork = TRUE)
    if (!identical(resolved, path)) {
      stopf("%s path resolves elsewhere: %s", label, path)
    }
  }
  path
}


make_network_graph <- function(ids, sample1, sample2, weights) {
  ids <- as.character(ids)
  if (length(ids) < 1L || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stopf("node IDs are empty, missing, or duplicated")
  }
  sample1 <- as.character(sample1)
  sample2 <- as.character(sample2)
  weights <- as.numeric(weights)
  if (!(length(sample1) == length(sample2) && length(sample2) == length(weights))) {
    stopf("edge vectors have unequal lengths")
  }
  if (anyNA(sample1) || anyNA(sample2) || anyNA(weights)) {
    stopf("edge table contains missing endpoints or weights")
  }
  if (!all(c(sample1, sample2) %in% ids)) {
    stopf("edge table contains a sample outside the node table")
  }
  if (any(sample1 == sample2)) {
    stopf("self-loop in edge table")
  }
  if (any(!is.finite(weights)) || any(weights <= 0)) {
    stopf("edge weights must be finite and positive")
  }
  order_key <- paste(pmin(sample1, sample2), pmax(sample1, sample2), sep = "\r")
  if (anyDuplicated(order_key)) {
    stopf("duplicate unordered pair in edge table")
  }
  if (length(sample1) == 0L) {
    graph <- make_empty_graph(n = length(ids), directed = FALSE)
    V(graph)$name <- ids
  } else {
    edges <- data.frame(
      from = sample1,
      to = sample2,
      weight = weights,
      stringsAsFactors = FALSE
    )
    vertices <- data.frame(name = ids, stringsAsFactors = FALSE)
    graph <- graph_from_data_frame(edges, directed = FALSE, vertices = vertices)
  }
  if (is_directed(graph)) {
    stopf("network graph is unexpectedly directed")
  }
  graph
}


validate_network_nodes <- function(nodes) {
  if (!identical(colnames(nodes), REQUIRED_NODES)) {
    stopf("node table fields are not exactly the SG network node schema")
  }
  ids <- as.character(nodes$sample)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stopf("node table IDs are missing, empty, or duplicated")
  }
  for (mode in c("raw", "strict")) {
    total <- suppressWarnings(as.numeric(nodes[[paste0(mode, "_total_cm")]]))
    degree <- suppressWarnings(as.numeric(nodes[[paste0(mode, "_positive_degree")]]))
    isolated <- suppressWarnings(as.numeric(nodes[[paste0(mode, "_positive_isolated")]]))
    if (anyNA(total) || anyNA(degree) || anyNA(isolated)) {
      stopf("%s node fields contain missing or non-numeric values", mode)
    }
    if (any(!is.finite(total)) || any(!is.finite(degree)) || any(!is.finite(isolated))) {
      stopf("%s node fields contain non-finite values", mode)
    }
    if (any(total < 0) || any(degree < 0)) {
      stopf("%s node fields cannot be negative", mode)
    }
    if (any(degree != floor(degree))) {
      stopf("%s node positive degree must be an integer", mode)
    }
    if (!all(isolated == 0 | isolated == 1)) {
      stopf("%s node positive isolated flag must be 0 or 1", mode)
    }
    if (!all((degree == 0) == (isolated == 1))) {
      stopf("%s node isolated flag contradicts positive degree", mode)
    }
    if (any(total[degree == 0] != 0)) {
      stopf("%s isolated node has positive total_cm", mode)
    }
    if (any(total[degree > 0] <= 0)) {
      stopf("%s positive-degree node has non-positive total_cm", mode)
    }
    if (sum(degree) %% 2 != 0) {
      stopf("%s node positive degree sum is not even", mode)
    }
  }
  ids
}


run_leiden_once <- function(graph, seed, resolution, ids) {
  degree <- as.integer(degree(graph))
  membership <- rep(NA_integer_, length(ids))
  if (ecount(graph) > 0L) {
    set.seed(as.integer(seed))
    clustered <- cluster_leiden(
      graph,
      objective_function = "modularity",
      weights = E(graph)$weight,
      resolution = as.numeric(resolution),
      n_iterations = LEIDEN_N_ITERATIONS
    )
    values <- as.integer(membership(clustered))
    if (length(values) != length(ids)) {
      stopf("Leiden membership length does not match node count")
    }
    membership[degree > 0L] <- values[degree > 0L]
    if (anyNA(membership[degree > 0L])) {
      stopf("Leiden returned NA for a non-isolated vertex")
    }
  }
  list(membership = membership, degree = degree)
}


partition_stats <- function(degree, membership) {
  nonisolated <- sum(degree > 0L)
  labels <- membership[!is.na(membership)]
  communities <- length(unique(labels))
  largest <- if (length(labels) == 0L) 0L else as.integer(max(table(labels)))
  empty <- sum(degree) == 0L
  degenerate <- nonisolated == 0L || communities <= 1L
  list(
    nonisolated_nodes = as.integer(nonisolated),
    nonisolated_communities = as.integer(communities),
    isolated_nodes = as.integer(sum(degree == 0L)),
    largest_community = as.integer(largest),
    empty_graph = empty,
    degenerate_partition = degenerate
  )
}


ari_on_common <- function(a, b) {
  keep <- !is.na(a) & !is.na(b)
  n <- as.integer(sum(keep))
  if (n < 2L) {
    return(list(ari = NA_real_, n = n))
  }
  value <- suppressWarnings(
    as.numeric(compare(as.integer(a[keep]), as.integer(b[keep]), method = "adjusted.rand"))
  )
  if (!is.finite(value)) {
    value <- NA_real_
  }
  list(ari = value, n = n)
}


setting_ari <- function(memberships, seeds) {
  n <- length(seeds)
  ari <- matrix(NA_real_, n, n)
  common <- matrix(NA_integer_, n, n)
  if (n >= 2L) {
    for (i in seq_len(n - 1L)) {
      for (j in (i + 1L):n) {
        result <- ari_on_common(memberships[[i]], memberships[[j]])
        ari[i, j] <- result$ari
        ari[j, i] <- result$ari
        common[i, j] <- result$n
        common[j, i] <- result$n
      }
    }
  }
  dimnames(ari) <- list(seeds, seeds)
  dimnames(common) <- list(seeds, seeds)
  list(ari = ari, common = common)
}


summarize_setting <- function(memberships, seeds) {
  n <- length(seeds)
  if (n != length(memberships)) {
    stopf("setting seeds and memberships have different lengths")
  }
  computed <- setting_ari(memberships, seeds)
  means <- rep(NA_real_, n)
  maxima <- rep(NA_real_, n)
  valid_counts <- integer(n)
  near <- rep(FALSE, n)
  for (i in seq_len(n)) {
    values <- computed$ari[i, ]
    if (n > 0L) {
      values[i] <- NA_real_
    }
    valid <- values[!is.na(values)]
    valid_counts[i] <- length(valid)
    if (length(valid) > 0L) {
      means[i] <- mean(valid)
      maxima[i] <- max(valid)
      near[i] <- maxima[i] >= NEAR_EQUIVALENT_ARI
    }
  }
  data.frame(
    seed = as.integer(seeds),
    seed_count_in_setting = as.integer(n),
    n_valid_ari_others = as.integer(valid_counts),
    mean_ari_others = means,
    max_ari_others = maxima,
    near_equivalent_repeat = near,
    stringsAsFactors = FALSE
  )
}


select_representative_seed <- function(seeds, setting_summary, tol = NEAR_TIE_TOL) {
  if (length(seeds) != nrow(setting_summary)) {
    stopf("representative seed and summary lengths differ")
  }
  means <- setting_summary$mean_ari_others
  if (all(is.na(means))) {
    tie_indices <- seq_along(seeds)
    tie_count <- length(tie_indices)
    selected <- tie_indices[which.min(seeds)]
    flags <- "all_mean_ari_na"
  } else {
    best <- max(means, na.rm = TRUE)
    tie_indices <- which(!is.na(means) & (best - means) <= tol)
    tie_count <- length(tie_indices)
    selected <- tie_indices[which.min(seeds[tie_indices])]
    flags <- if (tie_count > 1L) "mean_ari_tie" else ""
  }
  tie_seeds <- sort(as.integer(seeds[tie_indices]))
  list(
    selected_index = as.integer(selected),
    selected_seed = as.integer(seeds[selected]),
    tie_count = as.integer(tie_count),
    tied_seeds = paste(tie_seeds, collapse = ","),
    flags = flags
  )
}


read_tsv_or_gzip <- function(path, required_fields, label, compressed = FALSE) {
  absolute_path(path, label)
  connection <- if (compressed) gzfile(path, open = "rt") else file(path, open = "rt")
  on.exit(close(connection), add = TRUE)
  table <- read.delim(
    connection,
    header = TRUE,
    sep = "\t",
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  if (length(required_fields) > 0L) {
    required_fields <- as.character(required_fields)
    if (!identical(colnames(table), required_fields)) {
      missing <- setdiff(required_fields, colnames(table))
      extra <- setdiff(colnames(table), required_fields)
      stopf(
        "%s fields differ from required schema; missing=%s unused=%s expected_order=%s",
        label,
        if (length(missing) > 0L) paste(missing, collapse = ",") else "<none>",
        if (length(extra) > 0L) paste(extra, collapse = ",") else "<none>",
        paste(required_fields, collapse = ",")
      )
    }
  }
  table
}


write_tsv <- function(path, table, compressed = FALSE) {
  if (file.exists(path)) {
    stopf("refusing to overwrite existing output: %s", path)
  }
  if (compressed) {
    connection <- gzfile(path, open = "wb")
  } else {
    connection <- file(path, open = "w")
  }
  on.exit(close(connection), add = TRUE)
  write.table(
    table,
    file = connection,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE,
    na = "NA"
  )
}


empty_ari_rows <- function() {
  data.frame(
    mode = character(),
    threshold = numeric(),
    resolution = numeric(),
    seed_a = integer(),
    seed_b = integer(),
    common_nonisolated = integer(),
    n_nodes = integer(),
    ari = numeric(),
    near_equivalent = logical(),
    primary_setting = integer(),
    stringsAsFactors = FALSE
  )
}


selftest <- function() {
  ids <- c("s1", "s2", "s3", "s4", "s5", "s6")
  graph <- make_network_graph(
    ids,
    c("s1", "s2", "s4"),
    c("s2", "s3", "s5"),
    c(1, 2, 3)
  )
  stopifnot(!is_directed(graph), ecount(graph) == 3L, vcount(graph) == 6L)
  stopifnot(identical(V(graph)$name, ids))
  components_found <- components(graph, mode = "weak")
  stopifnot(components_found$membership[["s6"]] != components_found$membership[["s1"]])
  strength_values <- strength(graph, weights = E(graph)$weight)
  stopifnot(abs(strength_values[["s2"]] - 3) < 1e-12)
  stopifnot(abs(strength_values[["s6"]]) < 1e-12)

  first <- run_leiden_once(graph, 4101, 1, ids)
  second <- run_leiden_once(graph, 4101, 1, ids)
  third <- run_leiden_once(graph, 4102, 1, ids)
  stopifnot(identical(first$membership, second$membership))
  stopifnot(is.na(first$membership[[6L]]), !is.na(first$membership[[1L]]))
  partition <- partition_stats(first$degree, first$membership)
  stopifnot(partition$isolated_nodes == 1L, partition$nonisolated_nodes == 5L)

  empty_graph <- make_network_graph(ids, character(), character(), numeric())
  empty_run <- run_leiden_once(empty_graph, 4101, 1, ids)
  empty_strength <- strength(empty_graph, weights = E(empty_graph)$weight)
  empty_components <- components(empty_graph, mode = "weak")
  stopifnot(ecount(empty_graph) == 0L, all(is.na(empty_run$membership)))
  stopifnot(length(empty_strength) == length(ids), all(empty_strength == 0))
  stopifnot(length(empty_components$membership) == length(ids))
  empty_stats <- partition_stats(empty_run$degree, empty_run$membership)
  stopifnot(empty_stats$empty_graph, empty_stats$degenerate_partition)
  one_community <- partition_stats(c(2L, 2L, 2L, 0L), c(1L, 1L, 1L, NA_integer_))
  stopifnot(one_community$degenerate_partition)

  a <- c(1L, 1L, 1L, 2L, 2L, 2L, NA_integer_)
  b <- c(2L, 2L, 2L, 1L, 1L, 1L, NA_integer_)
  c_partition <- c(1L, 2L, 3L, 1L, 2L, 3L, NA_integer_)
  stopifnot(abs(ari_on_common(a, b)$ari - 1) < 1e-12)
  stopifnot(ari_on_common(a, c_partition)$n == 6L)
  stopifnot(is.na(ari_on_common(rep(NA_integer_, length(a)), a)$ari))
  near_pair <- ari_on_common(a, b)$ari >= NEAR_EQUIVALENT_ARI
  stopifnot(near_pair)

  seed_list <- c(4101L, 4102L, 4103L)
  membership_list <- list(a, b, c_partition)
  setting <- summarize_setting(membership_list, seed_list)
  choice <- select_representative_seed(seed_list, setting)
  stopifnot(choice$selected_seed == 4101L)
  stopifnot(choice$tie_count == 2L, choice$tied_seeds == "4101,4102")
  stopifnot(setting$mean_ari_others[[3L]] < setting$mean_ari_others[[1L]])

  empty_members <- list(rep(NA_integer_, 4L), rep(NA_integer_, 4L))
  empty_setting <- summarize_setting(empty_members, c(4101L, 4102L))
  empty_choice <- select_representative_seed(c(4101L, 4102L), empty_setting)
  stopifnot(empty_choice$selected_seed == 4101L, empty_choice$tie_count == 2L)
  stopifnot(all(!empty_setting$near_equivalent_repeat))

  valid_nodes <- data.frame(
    sample = c("s1", "s2", "s3", "s4"),
    raw_total_cm = c(3, 3, 0, 0),
    strict_total_cm = c(3, 3, 0, 0),
    raw_positive_degree = c(1, 1, 0, 0),
    strict_positive_degree = c(1, 1, 0, 0),
    raw_positive_isolated = c(0, 0, 1, 1),
    strict_positive_isolated = c(0, 0, 1, 1),
    stringsAsFactors = FALSE
  )
  stopifnot(identical(validate_network_nodes(valid_nodes), c("s1", "s2", "s3", "s4")))
  bad_isolated <- valid_nodes
  bad_isolated$raw_positive_isolated[[3L]] <- 0
  bad_isolated_error <- tryCatch(
    { validate_network_nodes(bad_isolated); NULL },
    error = function(e) conditionMessage(e)
  )
  stopifnot(
    is.character(bad_isolated_error),
    length(bad_isolated_error) == 1L,
    grepl("isolated", bad_isolated_error, fixed = TRUE)
  )
  bad_degree <- valid_nodes
  bad_degree$strict_positive_degree[[1L]] <- 1.5
  bad_degree_error <- tryCatch(
    { validate_network_nodes(bad_degree); NULL },
    error = function(e) conditionMessage(e)
  )
  stopifnot(
    is.character(bad_degree_error),
    length(bad_degree_error) == 1L,
    grepl("integer", bad_degree_error, fixed = TRUE)
  )
  legacy_nodes <- valid_nodes
  colnames(legacy_nodes)[colnames(legacy_nodes) == "sample"] <- "chrom"
  legacy_error <- tryCatch(
    { validate_network_nodes(legacy_nodes); NULL },
    error = function(e) conditionMessage(e)
  )
  stopifnot(
    is.character(legacy_error),
    length(legacy_error) == 1L,
    grepl("fields", legacy_error, fixed = TRUE)
  )
  cat("SELFTEST_OK\n")
}


run_stage <- function(config_path, node_path, output_dir) {
  config_path <- absolute_path(config_path, "config")
  node_path <- absolute_path(node_path, "node table")
  output_dir <- absolute_path(output_dir, "output directory")
  if (!dir.exists(output_dir)) {
    stopf("output directory does not exist: %s", output_dir)
  }

  expected_outputs <- c(
    "leiden_membership.tsv.gz", "leiden_summary.tsv",
    "leiden_community_sizes.tsv", "leiden_ari.tsv",
    "leiden_representative.tsv", "leiden_node_metrics.tsv",
    "leiden_metadata.tsv"
  )
  output_paths <- file.path(output_dir, expected_outputs)
  if (any(file.exists(output_paths))) {
    stopf("refusing to overwrite existing Leiden outputs in %s", output_dir)
  }

  config <- read_tsv_or_gzip(config_path, REQUIRED_CONFIG, "config")
  nodes <- read_tsv_or_gzip(node_path, REQUIRED_NODES, "node table")
  if (nrow(nodes) != EXPECTED_NODES) {
    stopf("node table has %d rows; expected %d", nrow(nodes), EXPECTED_NODES)
  }
  ids <- validate_network_nodes(nodes)
  if (nrow(config) == 0L) {
    stopf("Leiden config is empty")
  }
  if (!all(config$mode %in% c("raw", "strict"))) {
    stopf("config contains an unknown mode")
  }
  config$threshold <- as.numeric(config$threshold)
  config$resolution <- as.numeric(config$resolution)
  config$seed <- as.integer(config$seed)
  config$primary <- as.integer(config$primary)
  if (anyNA(config$threshold) || anyNA(config$resolution) || anyNA(config$seed) ||
      anyNA(config$primary)) {
    stopf("config contains missing numeric fields")
  }
  if (any(!is.finite(config$threshold)) || any(!is.finite(config$resolution))) {
    stopf("config contains non-finite threshold or resolution")
  }
  if (any(config$threshold <= 0) || any(config$resolution <= 0)) {
    stopf("threshold and resolution must be positive")
  }
  if (anyDuplicated(config$run_id)) {
    stopf("duplicate run IDs in config")
  }
  for (i in seq_len(nrow(config))) {
    absolute_path(config$edge_file[[i]], "edge file")
  }

  primary_setting <- abs(config$threshold - PRIMARY_THRESHOLD) < 1e-12 &
    abs(config$resolution - PRIMARY_RESOLUTION) < 1e-12
  if (any(config$primary == 1L & !primary_setting)) {
    stopf("a primary flag is set outside the primary threshold/resolution")
  }
  if (any(config$primary != 0L & config$primary != 1L)) {
    stopf("primary flags must be 0/1")
  }

  membership_rows <- list()
  community_rows <- list()
  summary_rows <- list()
  ari_rows <- list()
  rep_rows <- list()
  node_metric_rows <- list()
  membership_counter <- 0L

  modes <- unique(config$mode)
  for (mode in modes) {
    mode_rows <- config[config$mode == mode, , drop = FALSE]
    thresholds <- sort(unique(mode_rows$threshold))
    for (threshold in thresholds) {
      group <- mode_rows[abs(mode_rows$threshold - threshold) < 1e-12, , drop = FALSE]
      edge_files <- unique(group$edge_file)
      if (length(edge_files) != 1L) {
        stopf("mode %s threshold %s maps to %d edge files", mode, threshold, length(edge_files))
      }
      edge_file <- absolute_path(edge_files[[1L]], "edge file")
      edges <- read_tsv_or_gzip(edge_file, REQUIRED_EDGES, "edge file", compressed = TRUE)
      if (nrow(edges) > 0L) {
        edges$weight_cm <- as.numeric(edges$weight_cm)
        edges$sharing_fraction <- as.numeric(edges$sharing_fraction)
        if (anyNA(edges$weight_cm) || anyNA(edges$sharing_fraction)) {
          stopf("edge file contains missing numeric fields")
        }
        if (any(!is.finite(edges$weight_cm)) || any(!is.finite(edges$sharing_fraction))) {
          stopf("edge file contains non-finite numeric fields")
        }
        if (any(edges$sharing_fraction < threshold - 1e-12)) {
          stopf("edge file contains a pair below its threshold")
        }
      } else {
        edges$weight_cm <- numeric()
        edges$sharing_fraction <- numeric()
        edges$sample1 <- character()
        edges$sample2 <- character()
      }
      graph <- make_network_graph(ids, edges$sample1, edges$sample2, edges$weight_cm)
      components_found <- components(graph, mode = "weak")
      degree_values <- as.integer(degree(graph))
      strength_values <- as.numeric(strength(graph, weights = E(graph)$weight))
      node_metric_rows[[length(node_metric_rows) + 1L]] <- data.frame(
        mode = mode,
        threshold = threshold,
        edge_count = ecount(graph),
        sample = ids,
        degree = degree_values,
        strength_cm = strength_values,
        component = as.integer(components_found$membership),
        component_size = as.integer(components_found$csize[components_found$membership]),
        isolated = as.integer(degree_values == 0L),
        stringsAsFactors = FALSE
      )

      resolutions <- sort(unique(group$resolution))
      for (resolution in resolutions) {
        setting <- group[abs(group$resolution - resolution) < 1e-12, , drop = FALSE]
        setting <- setting[order(setting$seed), , drop = FALSE]
        seeds <- as.integer(setting$seed)
        if (anyDuplicated(seeds)) {
          stopf("duplicate seed in one setting: mode=%s threshold=%s resolution=%s", mode, threshold, resolution)
        }
        is_primary <- abs(threshold - PRIMARY_THRESHOLD) < 1e-12 &&
          abs(resolution - PRIMARY_RESOLUTION) < 1e-12
        if (is_primary) {
          if (!identical(sort(seeds), as.integer(PRIMARY_SEEDS))) {
            stopf("primary seeds are not exactly 4101:4110")
          }
          if (any(setting$primary != 1L)) {
            stopf("primary setting contains a non-primary row")
          }
        } else if (any(setting$primary == 1L)) {
          stopf("non-primary setting contains a primary row")
        }

        memberships <- vector("list", nrow(setting))
        computed <- vector("list", nrow(setting))
        for (i in seq_len(nrow(setting))) {
          result <- run_leiden_once(graph, seeds[[i]], resolution, ids)
          memberships[[i]] <- result$membership
          computed[[i]] <- result
          stats <- partition_stats(result$degree, result$membership)
          community_labels <- result$membership[!is.na(result$membership)]
          if (length(community_labels) > 0L) {
            community_sizes <- table(community_labels)
            community_rows[[length(community_rows) + 1L]] <- data.frame(
              run_id = setting$run_id[[i]],
              community = as.integer(names(community_sizes)),
              size = as.integer(community_sizes),
              stringsAsFactors = FALSE
            )
          }
          membership_counter <- membership_counter + 1L
          membership_rows[[length(membership_rows) + 1L]] <- data.frame(
            run_id = setting$run_id[[i]],
            sample = ids,
            community = result$membership,
            stringsAsFactors = FALSE
          )
        }

        setting_summary <- summarize_setting(memberships, seeds)
        if (nrow(setting_summary) != nrow(setting)) {
          stopf("setting summary row count mismatch")
        }
        representative_flag <- rep(0L, nrow(setting))
        representative_extra <- vector("list", nrow(setting))
        if (is_primary) {
          choice <- select_representative_seed(seeds, setting_summary)
          representative_flag[choice$selected_index] <- 1L
          for (i in seq_len(nrow(setting))) {
            means <- setting_summary$mean_ari_others
            tie_count <- if (all(is.na(means))) {
              nrow(setting)
            } else {
              sum(!is.na(means) & (max(means, na.rm = TRUE) - means) <= NEAR_TIE_TOL)
            }
            all_na <- all(is.na(means))
            tie_seeds <- if (all_na) {
              paste(sort(as.integer(seeds)), collapse = ",")
            } else {
              best <- max(means, na.rm = TRUE)
              paste(sort(as.integer(seeds[!is.na(means) & (best - means) <= NEAR_TIE_TOL])), collapse = ",")
            }
            representative_extra[[i]] <- list(
              tie_count = tie_count,
              tied_seeds = tie_seeds,
              flags = if (all_na) "all_mean_ari_na;mean_ari_tie" else if (tie_count > 1L) "mean_ari_tie" else ""
            )
          }
        }

        for (i in seq_len(nrow(setting))) {
          stats <- partition_stats(computed[[i]]$degree, computed[[i]]$membership)
          flags <- character()
          if (stats$empty_graph) flags <- c(flags, "empty_graph")
          if (stats$degenerate_partition) flags <- c(flags, "degenerate_partition")
          if (isTRUE(setting_summary$near_equivalent_repeat[[i]])) flags <- c(flags, "near_equivalent_repeat")
          if (setting_summary$n_valid_ari_others[[i]] == 0L) flags <- c(flags, "no_valid_ari_pair")
          if (is_primary) {
            if (nzchar(representative_extra[[i]]$flags)) {
              flags <- c(flags, strsplit(representative_extra[[i]]$flags, ";", fixed = TRUE)[[1L]])
            }
            if (representative_flag[[i]] == 1L) flags <- c(flags, "representative")
          }
          summary_rows[[length(summary_rows) + 1L]] <- data.frame(
            run_id = setting$run_id[[i]],
            mode = mode,
            threshold = threshold,
            resolution = resolution,
            seed = seeds[[i]],
            primary = setting$primary[[i]],
            edge_count = ecount(graph),
            n_nodes = length(ids),
            nonisolated_nodes = stats$nonisolated_nodes,
            nonisolated_communities = stats$nonisolated_communities,
            isolated_nodes = stats$isolated_nodes,
            largest_community = stats$largest_community,
            empty_graph = stats$empty_graph,
            degenerate_partition = stats$degenerate_partition,
            seed_count_in_setting = setting_summary$seed_count_in_setting[[i]],
            n_valid_ari_others = setting_summary$n_valid_ari_others[[i]],
            mean_ari_others = setting_summary$mean_ari_others[[i]],
            max_ari_others = setting_summary$max_ari_others[[i]],
            near_equivalent_repeat = setting_summary$near_equivalent_repeat[[i]],
            representative = representative_flag[[i]],
            flags = paste(unique(flags), collapse = ";"),
            stringsAsFactors = FALSE
          )
        }

        if (is_primary) {
          for (i in seq_len(nrow(setting))) {
            stats <- partition_stats(computed[[i]]$degree, computed[[i]]$membership)
            flags <- representative_extra[[i]]$flags
            if (stats$empty_graph) flags <- if (nzchar(flags)) paste(flags, "empty_graph", sep = ";") else "empty_graph"
            if (stats$degenerate_partition) flags <- if (nzchar(flags)) paste(flags, "degenerate_partition", sep = ";") else "degenerate_partition"
            if (isTRUE(setting_summary$near_equivalent_repeat[[i]])) flags <- if (nzchar(flags)) paste(flags, "near_equivalent_repeat", sep = ";") else "near_equivalent_repeat"
            rep_rows[[length(rep_rows) + 1L]] <- data.frame(
              mode = mode,
              threshold = threshold,
              resolution = resolution,
              seed = seeds[[i]],
              selected = representative_flag[[i]],
              mean_ari_others = setting_summary$mean_ari_others[[i]],
              max_ari_others = setting_summary$max_ari_others[[i]],
              n_valid_ari_others = setting_summary$n_valid_ari_others[[i]],
              seed_count_in_setting = setting_summary$seed_count_in_setting[[i]],
              tie_count = representative_extra[[i]]$tie_count,
              tied_seeds = representative_extra[[i]]$tied_seeds,
              empty_graph = stats$empty_graph,
              degenerate_partition = stats$degenerate_partition,
              near_equivalent_repeat = setting_summary$near_equivalent_repeat[[i]],
              flags = flags,
              stringsAsFactors = FALSE
            )
          }
        }

        if (nrow(setting) >= 2L) {
          computed_ari <- setting_ari(memberships, seeds)
          for (i in seq_len(nrow(setting) - 1L)) {
            for (j in (i + 1L):nrow(setting)) {
              value <- computed_ari$ari[i, j]
              ari_rows[[length(ari_rows) + 1L]] <- data.frame(
                mode = mode,
                threshold = threshold,
                resolution = resolution,
                seed_a = seeds[[i]],
                seed_b = seeds[[j]],
                common_nonisolated = computed_ari$common[i, j],
                n_nodes = length(ids),
                ari = value,
                near_equivalent = !is.na(value) && value >= NEAR_EQUIVALENT_ARI,
                primary_setting = if (is_primary) 1L else 0L,
                stringsAsFactors = FALSE
              )
            }
          }
        }
      }
    }
  }

  if (length(summary_rows) == 0L) stopf("no Leiden runs were produced")
  summary_table <- do.call(rbind, summary_rows)
  if (nrow(summary_table) != nrow(config)) {
    stopf("summary produced %d rows for %d config rows", nrow(summary_table), nrow(config))
  }
  if (anyDuplicated(summary_table$run_id)) {
    stopf("duplicate run IDs in Leiden summary")
  }
  membership_table <- do.call(rbind, membership_rows)
  community_table <- if (length(community_rows) > 0L) do.call(rbind, community_rows) else data.frame(
    run_id = character(), community = integer(), size = integer(), stringsAsFactors = FALSE
  )
  ari_table <- if (length(ari_rows) > 0L) do.call(rbind, ari_rows) else empty_ari_rows()
  representative_table <- if (length(rep_rows) > 0L) do.call(rbind, rep_rows) else data.frame(
    mode = character(), threshold = numeric(), resolution = numeric(), seed = integer(),
    selected = integer(), mean_ari_others = numeric(), max_ari_others = numeric(),
    n_valid_ari_others = integer(), seed_count_in_setting = integer(),
    tie_count = integer(), tied_seeds = character(), empty_graph = logical(),
    degenerate_partition = logical(), near_equivalent_repeat = logical(),
    flags = character(), stringsAsFactors = FALSE
  )
  node_metrics_table <- do.call(rbind, node_metric_rows)
  for (mode in c("raw", "strict")) {
    selected_rows <- representative_table[representative_table$mode == mode & representative_table$selected == 1L, , drop = FALSE]
    if (nrow(selected_rows) != 1L) {
      stopf("expected exactly one representative for mode %s, found %d", mode, nrow(selected_rows))
    }
  }

  metadata <- data.frame(
    key = c(
      "r_version", "igraph_version", "community_algorithm", "leiden_objective",
      "leiden_n_iterations", "seed_handling", "near_equivalent_ari_threshold",
      "primary_seeds", "primary_threshold", "primary_resolution",
      "ari_common_filter", "representative_rule", "node_count", "config_run_count",
      "loco", "k10_geography"
    ),
    value = c(
      R.version.string, as.character(packageVersion("igraph")), "igraph::cluster_leiden",
      "modularity", paste0(LEIDEN_N_ITERATIONS), "set.seed(seed) immediately before each run",
      paste0(NEAR_EQUIVALENT_ARI), paste(PRIMARY_SEEDS, collapse = ","),
      paste0(PRIMARY_THRESHOLD), paste0(PRIMARY_RESOLUTION),
      "common non-isolated sample IDs (membership NA on isolates)",
      "max mean ARI to other primary seeds, self excluded; ties reported and broken by lowest seed",
      nrow(nodes), nrow(config), "deferred", "not used for graph/clustering; deferred"
    ),
    stringsAsFactors = FALSE
  )

  write_tsv(output_paths[[1L]], membership_table, compressed = TRUE)
  write_tsv(output_paths[[2L]], summary_table)
  write_tsv(output_paths[[3L]], community_table)
  write_tsv(output_paths[[4L]], ari_table)
  write_tsv(output_paths[[5L]], representative_table)
  write_tsv(output_paths[[6L]], node_metrics_table)
  write_tsv(output_paths[[7L]], metadata)
  cat(sprintf(
    "LEIDEN_OK runs=%d membership_rows=%d community_rows=%d ari_rows=%d\n",
    nrow(config), nrow(membership_table), nrow(community_table), nrow(ari_table)
  ))
}


main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 1L && args[[1L]] == "selftest") {
    selftest()
    return(invisible(NULL))
  }
  if (length(args) == 4L && args[[1L]] == "run") {
    run_stage(args[[2L]], args[[3L]], args[[4L]])
    return(invisible(NULL))
  }
  stop("usage: lr1964_leiden.R selftest | lr1964_leiden.R run <config> <node_table> <abs_output_dir>", call. = FALSE)
}


main()
