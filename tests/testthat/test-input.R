test_that("list input stacks the two datasets", {
  set.seed(30)
  genes <- paste0("g", 1:6)
  x1 <- matrix(rnorm(8 * 6), nrow = 8, dimnames = list(NULL, genes))
  x2 <- matrix(rnorm(9 * 6), nrow = 9, dimnames = list(NULL, genes))
  
  # The same results are obtained from a list as from a single matrix.
  from_list <- dnapath(list(a = x1, b = x2), genes, n_perm = 10, seed = 1)
  from_matrix <- dnapath(rbind(x1, x2), genes, rep(c("a", "b"), c(8, 9)), 
                         n_perm = 10, seed = 1)
  expect_equal(from_list$pathway, from_matrix$pathway)
  expect_equal(from_list$param$x, from_matrix$param$x)
  expect_equal(from_list$param$groups, c("a", "b"))
  
  # Data frames can be used.
  from_df <- dnapath(list(a = as.data.frame(x1), b = as.data.frame(x2)), genes, 
                     n_perm = 10, seed = 1)
  expect_equal(from_df$pathway, from_list$pathway)
  
  # Samples that have identical values (for example, zero counts) should not
  # be combined or duplicated.
  x1[, 1:5] <- 0
  x2[, 1:5] <- 0
  results <- dnapath(list(x1, x2), genes, n_perm = 0)
  expect_equal(nrow(results$param$x), 17)
  expect_equal(unname(results$param$n), c(8, 9))
  expect_equal(results$param$x[, "g6"], c(x1[, 6], x2[, 6]))
})

test_that("genes missing from one dataset give a warning", {
  set.seed(31)
  x1 <- matrix(rnorm(8 * 5), nrow = 8, dimnames = list(NULL, paste0("g", 1:5)))
  x2 <- matrix(rnorm(9 * 5), nrow = 9, dimnames = list(NULL, paste0("g", 2:6)))
  expect_warning(
    results <- dnapath(list(x1, x2), paste0("g", 1:6), n_perm = 3),
    "2 of the genes in the pathway list are present in only one")
  # The missing values are filled in with zero.
  expect_equal(unname(results$param$x[9:17, "g1"]), rep(0, 9))
  expect_equal(unname(results$param$x[1:8, "g6"]), rep(0, 8))
  
  # No warning if the genes that are missing are not in any pathway.
  expect_no_warning(dnapath(list(x1, x2), paste0("g", 2:5), n_perm = 3))
  
  # Duplicate or missing gene names are errors.
  x_dup <- x1
  colnames(x_dup)[2] <- "g1"
  expect_error(dnapath(list(x_dup, x2), paste0("g", 1:6)), "Multiple columns")
  expect_error(dnapath(list(unname(x1), x2), paste0("g", 1:6)), "column names")
})

test_that("missing values and invalid labels are reported", {
  set.seed(32)
  x <- matrix(rnorm(12 * 4), nrow = 12, dimnames = list(NULL, paste0("g", 1:4)))
  groups <- rep(c("a", "b"), each = 6)
  
  x_na <- x
  x_na[1, 1] <- NA
  x_na[2, 2] <- NaN
  expect_warning(results <- dnapath(x_na, colnames(x), groups, n_perm = 3),
                 "Setting 2 missing \\(NA or NaN\\) gene expression values to 0")
  expect_equal(unname(results$param$x[1, 1]), 0)
  
  # Numeric labels with two values look like group labels, not probabilities.
  expect_error(dnapath(x, colnames(x), rep(c(2, 7), each = 6)),
               "two unique numbers")
  expect_error(dnapath(x, colnames(x), seq(1, 12)), "must be in \\[0, 1\\]")
  expect_error(dnapath(x, colnames(x), rep(c("a", "b", "c"), 4)), 
               "expected to equal 2")
  expect_error(dnapath(x, colnames(x)), "'group_labels' must be specified")
  expect_error(dnapath(x, colnames(x), groups, n_perm = -1), "n_perm")
})

test_that("the permutation test can be skipped", {
  set.seed(33)
  x <- matrix(rnorm(12 * 4), nrow = 12, dimnames = list(NULL, paste0("g", 1:4)))
  groups <- rep(c("a", "b"), each = 6)
  results <- dnapath(x, colnames(x), groups, n_perm = 0)
  expect_s3_class(results, "dnapath")
  expect_true(is.na(results$pathway$p_value_path))
  expect_true(is.finite(results$pathway$d_pathway))
  expect_equal(results$pathway$n_perm, 0)
  expect_output(print(results))
})

test_that("probabilistic group labels can be used", {
  set.seed(34)
  n <- 20
  x <- matrix(rnorm(n * 8), nrow = n, dimnames = list(NULL, paste0("g", 1:8)))
  x <- x + rnorm(n) # Add a shared factor so that the genes are correlated.
  prob <- runif(n)
  pathway_list <- list(p1 = paste0("g", 1:4), p2 = paste0("g", 4:8))
  
  for(method in list(run_pcor, run_corr)) {
    results <- dnapath(x, pathway_list, prob, network_inference = method, 
                       n_perm = 10, seed = 1)
    expect_s3_class(results, "dnapath_list")
    p_values <- sapply(results$pathway, function(path) path$p_value_path)
    expect_true(all(p_values > 0 & p_values <= 1))
    expect_equal(rowSums(results$param$group_prob), rep(1, n))
    expect_s3_class(summary(results), "tbl")
    
    # A two column matrix of weights gives the same results.
    results2 <- dnapath(x, pathway_list, cbind(A = 2 * prob, B = 2 * (1 - prob)), 
                        network_inference = method, n_perm = 10, seed = 1)
    expect_equal(results2$pathway, results$pathway)
  }
})

test_that("pathways with fewer than two genes in the data are removed", {
  set.seed(35)
  x <- matrix(rnorm(12 * 4), nrow = 12, dimnames = list(NULL, paste0("g", 1:4)))
  groups <- rep(c("a", "b"), each = 6)
  results <- dnapath(x, list(a = c("g1", "zz"), b = c("g1", "g2", "g3")), groups, 
                     n_perm = 3)
  expect_length(results, 1)
  expect_equal(names(results), "b")
  expect_equal(results$param$n_pathways, 2)
  
  # Only one gene in the data is in any pathway.
  expect_warning(results <- dnapath(x, list(c("g1", "zz")), groups, n_perm = 3),
                 "No pathways were present")
  expect_null(results)
})

test_that("integer expression data gives the same results as doubles", {
  set.seed(36)
  x <- matrix(rpois(16 * 5, 30), nrow = 16, dimnames = list(NULL, paste0("g", 1:5)))
  storage.mode(x) <- "integer"
  groups <- rep(c("a", "b"), each = 8)
  for(method in list(run_pcor, run_corr)) {
    from_int <- dnapath(x, colnames(x), groups, method, n_perm = 10, seed = 1)
    from_dbl <- dnapath(x + 0.0, colnames(x), groups, method, n_perm = 10, seed = 1)
    expect_equal(from_int$pathway, from_dbl$pathway)
    expect_type(from_int$param$x, "double")
  }
})
