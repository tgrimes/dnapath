test_that("results do not depend on the order of the rows", {
  set.seed(10)
  n <- 20
  p <- 12
  x <- matrix(rnorm(n * p), nrow = n, ncol = p)
  colnames(x) <- paste0("g", 1:p)
  # Group labels that are not sorted.
  groups <- sample(rep(c("a", "b"), each = n / 2))
  
  results <- dnapath(x, colnames(x), groups, n_perm = 5, seed = 1)
  
  # The observed pathway score should match a direct calculation.
  nw1 <- run_pcor(x[groups == groups[1], ])
  nw2 <- run_pcor(x[groups != groups[1], ])
  expect_equal(results$pathway$d_pathway, dnapath:::d_pathwayC(nw1, nw2, 2))
  expect_equal(results$pathway$d_genes, dnapath:::d_genesC(nw1, nw2, 2))
  expect_equal(results$pathway$d_edges, dnapath:::d_edgesC(nw1, nw2, 2))
  
  # Shuffling the rows should not change the observed scores.
  index <- sample(n)
  results_shuffled <- dnapath(x[index, ], colnames(x), groups[index], 
                              n_perm = 5, seed = 1)
  # Group 1 is whichever label appears first, so compare both orderings.
  expect_equal(results$pathway$d_pathway, results_shuffled$pathway$d_pathway)
  expect_equal(results$pathway$d_edges, results_shuffled$pathway$d_edges)
})

test_that("permutations are distinct relabelings of the samples", {
  set.seed(11)
  n <- 6
  x <- matrix(rnorm(n * 4), nrow = n, ncol = 4)
  colnames(x) <- paste0("g", 1:4)
  groups <- rep(c("a", "b"), each = 3)
  
  # Record the weights that are passed into the network inference method.
  record <- new.env()
  record$weights <- list()
  network_inference <- function(x, weights, ...) {
    record$weights[[length(record$weights) + 1]] <- weights
    run_corr(x, weights = weights)
  }
  
  # There are choose(6, 3) / 2 - 1 = 9 distinct ways to relabel the samples.
  expect_warning(
    results <- dnapath(x, colnames(x), groups, network_inference, 
                       n_perm = 100, early_stop = FALSE),
    "Only 9 permutations are possible")
  expect_equal(results$param$n_perm, 9)
  
  # Group 1 weights are every other entry; the first is the original labeling.
  w1 <- record$weights[seq(1, length(record$weights), by = 2)]
  expect_length(w1, 10)
  expect_true(all(sapply(w1, sum) == 3))
  # Each split (and its complement) should appear exactly once.
  splits <- sapply(w1, function(w) {
    min(paste(which(w == 1), collapse = ""), paste(which(w == 0), collapse = ""))
  })
  expect_equal(length(unique(splits)), 10)
})

test_that("sequential stopping gives valid and consistent p-values", {
  set.seed(15)
  n <- 40
  p <- 60
  x <- matrix(rnorm(n * p), nrow = n, ncol = p)
  colnames(x) <- paste0("g", 1:p)
  groups <- rep(c("a", "b"), each = n / 2)
  # Add a strong difference in the correlation structure of the first pathway.
  x[groups == "a", 1:6] <- x[groups == "a", 1:6] + 3 * rnorm(n / 2)
  pathway_list <- split(colnames(x), rep(1:6, each = 10))
  
  n_perm <- 50
  n_exceed <- 5
  full <- dnapath(x, pathway_list, groups, network_inference = run_corr, 
                  n_perm = n_perm, seed = 1, early_stop = FALSE)
  seq <- dnapath(x, pathway_list, groups, network_inference = run_corr, 
                 n_perm = n_perm, seed = 1, early_stop = TRUE, 
                 n_exceed = n_exceed)
  
  n_used <- sapply(seq$pathway, function(path) path$n_perm)
  stopped <- sapply(seq$pathway, function(path) path$early_stop)
  p_seq <- sapply(seq$pathway, function(path) path$p_value_path)
  p_full <- sapply(full$pathway, function(path) path$p_value_path)
  
  # Without early stopping, all permutations are used for every pathway.
  expect_true(all(sapply(full$pathway, function(path) path$n_perm) == n_perm))
  expect_false(any(sapply(full$pathway, function(path) path$early_stop)))
  
  # This example should contain both stopped and completed pathways.
  expect_true(any(stopped))
  expect_false(all(stopped))
  
  # Pathways that are not stopped have the same results as the full test.
  expect_equal(p_seq[!stopped], p_full[!stopped])
  expect_true(all(n_used[!stopped] == n_perm))
  expect_equal(seq$pathway[[which(!stopped)[1]]]$p_value_genes,
               full$pathway[[which(!stopped)[1]]]$p_value_genes)
  
  # Stopped pathways have p-value equal to n_exceed / (permutations used), 
  # which is at least n_exceed / n_perm.
  expect_equal(p_seq[stopped], n_exceed / n_used[stopped])
  expect_true(all(p_seq[stopped] >= n_exceed / n_perm))
  expect_true(all(p_full[stopped] >= n_exceed / n_perm))
  
  # The observed scores are unaffected by early stopping.
  expect_equal(sapply(seq$pathway, function(path) path$d_pathway),
               sapply(full$pathway, function(path) path$d_pathway))
  
  expect_s3_class(summary(seq), "tbl")
  expect_s3_class(summary(seq[[1]]), "tbl")
})


test_that("edge-level results can be dropped for early-stopped pathways", {
  set.seed(15)
  n <- 40
  p <- 60
  x <- matrix(rnorm(n * p), nrow = n, ncol = p)
  colnames(x) <- paste0("g", 1:p)
  groups <- rep(c("a", "b"), each = n / 2)
  x[groups == "a", 1:6] <- x[groups == "a", 1:6] + 3 * rnorm(n / 2)
  pathway_list <- split(colnames(x), rep(1:6, each = 10))
  
  all_edges <- dnapath(x, pathway_list, groups, network_inference = run_corr, 
                       n_perm = 50, seed = 1, n_exceed = 5)
  completed <- dnapath(x, pathway_list, groups, network_inference = run_corr, 
                       n_perm = 50, seed = 1, n_exceed = 5, 
                       keep_edges = "completed")
  stopped <- sapply(completed$pathway, function(path) path$early_stop)
  expect_true(any(stopped))
  expect_false(all(stopped))
  
  has_edges <- sapply(completed$pathway, function(path) !is.null(path$nw1))
  expect_equal(has_edges, !stopped)
  expect_true(all(sapply(all_edges$pathway, function(path) !is.null(path$nw1))))
  expect_lt(as.numeric(object.size(completed)), as.numeric(object.size(all_edges)))
  
  # Pathway and gene level results are unaffected.
  expect_equal(summarize_pathways(completed), summarize_pathways(all_edges))
  expect_equal(summarize_genes(completed), summarize_genes(all_edges))
  i <- which(stopped)[1]
  expect_s3_class(summary(completed[[i]]), "tbl")
  expect_output(print(completed[[i]]))
  
  # Edge-level summaries give an informative error for stopped pathways.
  expect_error(summarize_edges(completed[[i]]), "were not stored")
  expect_error(get_networks(completed[[i]]), "were not stored")
  expect_error(plot(completed[[i]]), "were not stored")
  # The same error is given when igraph is not installed.
  local_mocked_bindings(check_igraph = function() stop("igraph is missing"),
                        .package = "dnapath")
  expect_error(plot(completed[[i]]), "were not stored")
  j <- which(!stopped)[1]
  expect_equal(summarize_edges(completed[[j]]), summarize_edges(all_edges[[j]]))
  
  expect_error(dnapath(x, pathway_list, groups, keep_edges = "none"), 
               "keep_edges")
})

test_that("early stopping is applied separately for each lp", {
  set.seed(20)
  n <- 30
  p <- 24
  x <- matrix(rnorm(n * p), nrow = n, ncol = p)
  colnames(x) <- paste0("g", 1:p)
  groups <- rep(c("a", "b"), each = n / 2)
  pathway_list <- split(colnames(x), rep(1:3, each = 8))
  
  results <- dnapath(x, pathway_list, groups, network_inference = run_corr, 
                     n_perm = 40, lp = c(1, 2), seed = 2, n_exceed = 5)
  expect_named(results, c("lp = 1", "lp = 2"))
  for(k in 1:2) {
    single <- dnapath(x, pathway_list, groups, network_inference = run_corr, 
                      n_perm = 40, lp = k, seed = 2, n_exceed = 5)
    expect_equal(sapply(results[[k]]$pathway, function(path) path$p_value_path),
                 sapply(single$pathway, function(path) path$p_value_path))
    expect_equal(sapply(results[[k]]$pathway, function(path) path$n_perm),
                 sapply(single$pathway, function(path) path$n_perm))
    expect_equal(results[[k]]$pathway[[1]]$p_value_genes, 
                 single$pathway[[1]]$p_value_genes)
  }
})

test_that("all permutations are enumerated for probabilistic labels", {
  perms <- dnapath:::all_permutations(4)
  expect_equal(dim(perms), c(4, 24))
  expect_equal(perms[, 1], 1:4)
  expect_true(all(apply(perms, 2, function(perm) all(sort(perm) == 1:4))))
  expect_equal(ncol(unique(perms, MARGIN = 2)), 24)
  expect_equal(dnapath:::all_permutations(1), matrix(1L, 1, 1))
  
  set.seed(21)
  x <- matrix(rnorm(4 * 3), nrow = 4)
  colnames(x) <- paste0("g", 1:3)
  record <- new.env()
  record$weights <- list()
  network_inference <- function(x, weights, ...) {
    record$weights[[length(record$weights) + 1]] <- weights
    run_corr(x, weights = weights)
  }
  expect_warning(
    results <- dnapath(x, colnames(x), c(0.9, 0.7, 0.3, 0.2), network_inference, 
                       n_perm = 100, early_stop = FALSE),
    "Only 23 permutations are possible")
  expect_equal(results$param$n_perm, 23)
  # The original labeling plus 23 distinct permutations of it.
  w1 <- record$weights[seq(1, length(record$weights), by = 2)]
  expect_length(unique(w1), 24)
})

test_that("sampled permutations are distinct and exclude the observed labeling", {
  set.seed(26)
  key <- function(split, N) {
    in_split <- logical(N)
    in_split[split] <- TRUE
    if(!in_split[1]) in_split <- !in_split # A split and its complement match.
    paste(which(in_split), collapse = ",")
  }
  # Few enough splits to enumerate (125 distinct splits other than the 
  # observed one), and too many to enumerate.
  for(N in c(10, 24)) {
    splits <- dnapath:::sample_splits(N, N / 2, 100)
    expect_equal(dim(splits), c(N / 2, 100))
    keys <- apply(splits, 2, key, N = N)
    expect_equal(length(unique(keys)), 100)
    expect_false(key(1:(N / 2), N) %in% keys)
  }
  # All of the available splits can be requested, except for one.
  splits <- dnapath:::sample_splits(10, 5, 124)
  expect_equal(length(unique(apply(splits, 2, key, N = 10))), 124)
  
  # Unequal group sizes: a split and its complement are different.
  splits <- dnapath:::sample_splits(9, 3, 80)
  keys <- apply(splits, 2, function(split) paste(sort(split), collapse = ","))
  expect_equal(length(unique(keys)), 80)
  expect_false("1,2,3" %in% keys)
  
  for(N in c(5, 9)) {
    perms <- dnapath:::sample_permutations(N, 100)
    expect_equal(dim(perms), c(N, 100))
    expect_true(all(apply(perms, 2, function(perm) all(sort(perm) == 1:N))))
    keys <- apply(perms, 2, paste, collapse = ",")
    expect_equal(length(unique(keys)), 100)
    expect_false(paste(1:N, collapse = ",") %in% keys)
  }
})
