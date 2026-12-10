test_that("run_corr returns the correlation matrix", {
  set.seed(12)
  n <- 30
  p <- 8
  x <- matrix(rnorm(n * p), nrow = n, ncol = p)
  x[, 3] <- round(x[, 3]) # Create ties.
  x[, 6] <- 1 # A gene with no variability.
  index <- c(1:5, 7:8)
  
  expected <- matrix(0, p, p)
  expected[index, index] <- cor(x[, index])
  diag(expected) <- 0
  expect_equal(run_corr(x), expected)
  
  # Known group labels: only the samples with weight 1 are used.
  w <- rep(c(1, 0), each = n / 2)
  expected[index, index] <- cor(x[w == 1, index], method = "spearman")
  diag(expected) <- 0
  expect_equal(run_corr(x, weights = w, method = "spearman"), expected)
  
  # Probabilistic group labels: compare with the pairwise weighted correlation.
  skip_if_not_installed("wCorr")
  w <- runif(n)
  for(method in c("pearson", "spearman")) {
    expected <- matrix(0, p, p)
    for(i in index) {
      for(j in index) {
        if(i != j) {
          expected[i, j] <- wCorr::weightedCorr(x[, i], x[, j], method = method,
                                                weights = w)
        }
      }
    }
    expect_equal(run_corr(x, weights = w, method = method), expected)
  }
})

test_that("run_pcor matches corpcor", {
  skip_if_not_installed("corpcor")
  set.seed(13)
  pcor_corpcor <- function(x, w = NULL) {
    if(is.null(w)) {
      mat <- corpcor::pcor.shrink(x, verbose = FALSE)
    } else {
      mat <- corpcor::pcor.shrink(x, w = w, verbose = FALSE)
    }
    mat <- matrix(as.numeric(mat), nrow = nrow(mat))
    diag(mat) <- 0
    mat
  }
  
  # Cover both more samples than genes and more genes than samples.
  for(dims in list(c(40, 10), c(15, 40))) {
    x <- matrix(rnorm(dims[1] * dims[2]), nrow = dims[1]) + rnorm(dims[1])
    expect_equal(run_pcor(x), pcor_corpcor(x))
    w <- runif(dims[1])
    expect_equal(run_pcor(x, weights = w), pcor_corpcor(x, w))
    w <- rep(c(1, 0), length.out = dims[1])
    expect_equal(run_pcor(x, weights = w), pcor_corpcor(x[w == 1, ]))
  }
})

test_that("DC scores follow the definition in Grimes et al. (2019)", {
  set.seed(14)
  nw1 <- matrix(rnorm(36), 6, 6)
  nw1 <- nw1 + t(nw1)
  nw2 <- matrix(rnorm(36), 6, 6)
  nw2 <- nw2 + t(nw2)
  diff <- abs(nw1 - nw2)
  # The score for a set of edges: (mean of |difference|^lp)^(1 / lp) if 
  # lp >= 1, with the outer exponent removed if lp < 1.
  dc_score <- function(d, lp) {
    if(lp >= 1) mean(d^lp)^(1 / lp) else mean(d^lp)
  }
  for(lp in c(0.5, 1, 2, 3)) {
    scores <- dnapath:::dc_scoresC(nw1, nw2, lp)
    expect_equal(scores$pathway, dc_score(diff[lower.tri(diff)], lp))
    expect_equal(scores$genes, sapply(1:6, function(i) dc_score(diff[i, -i], lp)))
    expect_equal(scores$edges, 
                 sapply(diff[lower.tri(diff)], function(d) dc_score(d, lp)))
    
    # The individual functions agree with the combined one.
    expect_equal(dnapath:::d_pathwayC(nw1, nw2, lp), scores$pathway)
    expect_equal(dnapath:::d_genesC(nw1, nw2, lp), scores$genes)
    expect_equal(dnapath:::d_edgesC(nw1, nw2, lp), scores$edges)
  }
  # If every association differs by 1, then every score is 1.
  expect_equal(dnapath:::d_pathwayC(diag(3), matrix(1, 3, 3), 2), 1)
  expect_equal(dnapath:::d_genesC(diag(3), matrix(1, 3, 3), 2), rep(1, 3))
})

test_that("run_pcor handles different input types", {
  set.seed(16)
  x <- matrix(rnorm(30 * 6), nrow = 30) + rnorm(30)
  colnames(x) <- paste0("g", 1:6)
  expected <- run_pcor(x)
  expect_equal(run_pcor(as.data.frame(x)), expected)
  expect_equal(colnames(expected), colnames(x))
  expect_equal(diag(expected), rep(0, 6))
  expect_equal(expected, t(expected), ignore_attr = TRUE)
  
  # Integer matrix.
  x_int <- matrix(rpois(30 * 6, 20), nrow = 30)
  x_dbl <- x_int + 0.0
  expect_equal(run_pcor(x_int), run_pcor(x_dbl))
  
  # Ranks are computed within the samples that are used.
  w <- rep(c(1, 0), each = 15)
  expect_equal(run_pcor(x, weights = w, ranks = TRUE),
               run_pcor(apply(x[w == 1, ], 2, rank)), ignore_attr = TRUE)

  # With probabilistic weights, weighted ranks are used (as in run_corr()).
  # Ranking the weighted ranks again does not change them.
  w_soft <- seq(0.05, 0.95, length.out = 30)
  x_wranks <- apply(x, 2, dnapath:::weighted_rank, weights = w_soft)
  expect_equal(run_pcor(x, weights = w_soft, ranks = TRUE),
               run_pcor(x_wranks, weights = w_soft))
  expect_false(isTRUE(all.equal(run_pcor(x, weights = w_soft, ranks = TRUE),
                                run_pcor(apply(x, 2, rank), weights = w_soft))))
  
  # A gene that is constant has no associations.
  x[, 2] <- 3
  expect_true(all(run_pcor(x)[2, ] == 0))
  
  # Too few samples in a group.
  expect_error(run_pcor(x[1:2, ]), "Sample size too small")
})

test_that("the pseudoinverse fallback for run_pcor matches corpcor", {
  skip_if_not_installed("corpcor")
  set.seed(17)
  # More genes than samples with no shrinkage: the correlation matrix is 
  # singular and cannot be inverted directly.
  x <- matrix(rnorm(8 * 15), nrow = 8) + rnorm(8)
  for(w in list(rep(1, 8), runif(8))) {
    # (corpcor warns that a pseudoinverse is used.)
    expected <- suppressWarnings(
      corpcor::pcor.shrink(x, lambda = 0, w = w, verbose = FALSE))
    expected <- matrix(as.numeric(expected), nrow = 15)
    diag(expected) <- 0
    expect_equal(dnapath:::pcor_shrink_pinv(x, w, lambda = 0), expected,
                 tolerance = 1e-6)
  }
})

test_that("samples are selected from the weights", {
  expect_equal(dnapath:::get_sample_index(NULL, 4), 1:4)
  expect_equal(dnapath:::get_sample_index(c(1, 0, 0, 1), 4), c(1, 4))
  expect_equal(dnapath:::get_sample_index(c(0.9, 0.2, 0.5, 0.4), 4), c(1, 3))
  expect_equal(dnapath:::get_sample_index(c(0.9, 0.2, 0.5, 0.4), 4, soft = "keep"), 
               1:4)
})

test_that("weighted ranks reduce to the usual ranks", {
  set.seed(18)
  x <- round(rnorm(20), 1) # Contains ties.
  expect_equal(dnapath:::weighted_rank(x, rep(1, 20)), rank(x))
  
  skip_if_not_installed("wCorr")
  w <- runif(20)
  expect_equal(dnapath:::weighted_rank(x, w), wCorr:::wrank(x, w))
})

test_that("the other network inference methods return valid association matrices", {
  set.seed(19)
  n <- 30
  p <- 7
  x <- matrix(rnorm(n * p), nrow = n) + rnorm(n)
  colnames(x) <- paste0("g", 1:p)
  x[, 4] <- 1 # A gene with no variability.
  w <- rep(c(1, 0), each = n / 2)
  
  expect_valid <- function(scores) {
    expect_equal(dim(scores), c(p, p))
    expect_true(all(is.finite(scores)))
    expect_equal(scores, t(scores), ignore_attr = TRUE)
    expect_true(all(diag(scores) == 0))
    expect_true(all(scores[4, ] == 0))
    expect_equal(colnames(scores), colnames(x))
  }
  
  expect_valid(run_silencer(x))
  expect_valid(run_silencer(x, weights = w))
  expect_valid(run_pcor_fdr(x, weights = w))
  expect_valid(run_corr(x, weights = w, threshold = 0.3))
  
  # The two groups should give different networks.
  expect_false(isTRUE(all.equal(run_silencer(x, weights = w), 
                                run_silencer(x, weights = 1 - w))))
  
  # These methods can be used in dnapath().
  groups <- rep(c("a", "b"), each = n / 2)
  for(method in list(run_silencer, run_pcor_fdr)) {
    results <- dnapath(x, colnames(x), groups, network_inference = method, 
                       n_perm = 3, seed = 1)
    expect_s3_class(results, "dnapath")
  }
  
  if(requireNamespace("minet", quietly = TRUE)) {
    expect_valid(run_aracne(x, weights = w))
    expect_valid(run_clr(x, weights = w))
    expect_valid(run_mrnet(x, weights = w))
  }
  if(requireNamespace("huge", quietly = TRUE)) {
    expect_valid(suppressMessages(run_glasso(x, weights = w)))
  }
  if(requireNamespace("bc3net", quietly = TRUE)) {
    expect_valid(run_c3net(x, weights = w, mtc = FALSE))
    expect_valid(run_bc3net(x, weights = w, boot = 5, mtc1 = FALSE, mtc2 = FALSE))
  }
  if(requireNamespace("GENIE3", quietly = TRUE)) {
    expect_valid(run_genie3(x, weights = w, nTrees = 20))
  }
})

test_that("a gene that is constant within one group is handled by every method", {
  set.seed(22)
  n <- 30
  p <- 6
  x <- matrix(rnorm(n * p), nrow = n) + rnorm(n)
  colnames(x) <- paste0("g", 1:p)
  groups <- rep(c("a", "b"), each = n / 2)
  # Gene 3 varies across all samples, but is constant within group "a".
  x[groups == "a", 3] <- 2
  w <- as.numeric(groups == "a")
  
  methods <- list(run_pcor = run_pcor, run_corr = run_corr, 
                  run_corr_spearman = function(x, ...) run_corr(x, method = "spearman", ...),
                  run_silencer = run_silencer, run_pcor_fdr = run_pcor_fdr)
  if(requireNamespace("minet", quietly = TRUE)) {
    methods <- c(methods, list(run_aracne = run_aracne, run_clr = run_clr, 
                               run_mrnet = run_mrnet))
  }
  if(requireNamespace("huge", quietly = TRUE)) {
    methods <- c(methods, list(run_glasso = function(x, ...) {
      suppressMessages(run_glasso(x, ...))
    }))
  }
  if(requireNamespace("bc3net", quietly = TRUE)) {
    methods <- c(methods, list(run_c3net = function(x, ...) run_c3net(x, mtc = FALSE, ...)))
  }
  if(requireNamespace("GENIE3", quietly = TRUE)) {
    methods <- c(methods, list(run_genie3 = function(x, ...) run_genie3(x, nTrees = 20, ...)))
  }
  
  for(name in names(methods)) {
    scores <- methods[[name]](x, weights = w)
    expect_true(all(is.finite(scores)), info = name)
    expect_equal(dim(scores), c(p, p), info = name)
    # The gene has no associations in the group where it is constant.
    expect_true(all(scores[3, ] == 0), info = name)
    
    # The full analysis runs without error or warning, with early stopping.
    expect_no_warning(
      results <- dnapath(x, colnames(x), groups, network_inference = methods[[name]], 
                         n_perm = 15, seed = 1, n_exceed = 3))
    expect_s3_class(results, "dnapath")
    expect_true(all(is.finite(results$pathway$d_genes)), info = name)
  }
})

test_that("the compiled correlation matches cor()", {
  set.seed(23)
  x <- matrix(rnorm(25 * 7), nrow = 25) + rnorm(25)
  expected <- cor(x)
  diag(expected) <- 0
  ones <- rep(1, 25)
  expect_equal(dnapath:::cor_weightedC(x, ones, integer(0), integer(0)), expected)
  
  # Subsets of the rows and columns are selected by index.
  rows <- c(2, 5, 6, 9, 20, 21, 25)
  cols <- c(7, 1, 4)
  expected <- cor(x[rows, cols])
  diag(expected) <- 0
  expect_equal(dnapath:::cor_weightedC(x, rep(1, 7), rows, cols), expected)
  
  # Weighted correlation.
  w <- runif(25)
  expected <- cov.wt(x, wt = w / sum(w), cor = TRUE)$cor
  diag(expected) <- 0
  expect_equal(dnapath:::cor_weightedC(x, w, integer(0), integer(0)), expected)
  
  # A constant column has zero correlations.
  x[, 2] <- 1
  expect_true(all(dnapath:::cor_weightedC(x, ones, integer(0), integer(0))[2, ] == 0))
  
  expect_error(dnapath:::cor_weightedC(x, 1, 26L, integer(0)), "Invalid row index")
  expect_error(dnapath:::cor_weightedC(x, ones[-1], integer(0), integer(0)), "weights")
})

test_that("the compiled permutation counts match a direct calculation", {
  set.seed(24)
  p <- 6
  sym <- function() {
    mat <- matrix(rnorm(p * p), p, p)
    mat + t(mat)
  }
  for(lp in c(0.5, 1, 2)) {
    obs <- dnapath:::dc_scoresC(sym(), sym(), lp)
    gene_up <- rev(order(obs$genes, decreasing = TRUE))
    edge_up <- rev(order(obs$edges, decreasing = TRUE))
    count_genes <- count_genes_mono <- rep(1, p)
    count_edges <- count_edges_mono <- rep(1, p * (p - 1) / 2)
    expected <- list(path = 0, genes = count_genes, edges = count_edges,
                     genes_mono = count_genes_mono, edges_mono = count_edges_mono)
    counts <- expected
    
    for(i in 1:20) {
      nw1 <- sym()
      nw2 <- sym()
      perm <- dnapath:::dc_scoresC(nw1, nw2, lp)
      # Direct calculation of the step-down procedure: the cumulative max of 
      # the permuted scores in increasing order of the observed scores.
      step_down <- function(d_perm, up) {
        out <- numeric(length(d_perm))
        out[up] <- cummax(d_perm[up])
        out
      }
      expected$path <- as.numeric(perm$pathway >= obs$pathway)
      expected$genes <- expected$genes + (perm$genes >= obs$genes)
      expected$edges <- expected$edges + (perm$edges >= obs$edges)
      expected$genes_mono <- expected$genes_mono + 
        (step_down(perm$genes, gene_up) >= obs$genes)
      expected$edges_mono <- expected$edges_mono + 
        (step_down(perm$edges, edge_up) >= obs$edges)
      
      counts <- dnapath:::update_countsC(
        nw1, nw2, lp, obs$pathway, obs$genes, obs$edges, gene_up, edge_up,
        counts$genes, counts$edges, counts$genes_mono, counts$edges_mono)
      expect_equal(counts, expected)
    }
    # The step-down counts can never be smaller than the unadjusted counts.
    expect_true(all(counts$genes_mono >= counts$genes))
    expect_true(all(counts$edges_mono >= counts$edges))
  }
})

test_that("invalid output from a network inference method is reported", {
  set.seed(25)
  x <- matrix(rnorm(20 * 5), nrow = 20, dimnames = list(NULL, paste0("g", 1:5)))
  groups <- rep(c("a", "b"), each = 10)
  
  # Non-finite association scores are set to 0 with a warning.
  with_nan <- function(x, weights, ...) {
    scores <- run_corr(x, weights = weights)
    scores[1, 2] <- scores[2, 1] <- NaN
    scores
  }
  expect_warning(
    results <- dnapath(x, colnames(x), groups, with_nan, n_perm = 10, seed = 1),
    "non-finite association scores \\(NA, NaN, or Inf\\) for 1 pathway")
  expect_false(is.na(results$pathway$p_value_path))
  expect_true(all(is.finite(results$pathway$d_edges)))
  expect_null(attr(results, "nonfinite"))
  
  # The wrong shape of output is an error.
  wrong_shape <- function(x, weights, ...) run_corr(x, weights = weights)[, -1]
  expect_error(dnapath(x, colnames(x), groups, wrong_shape, n_perm = 3),
               "must return a p by p numeric matrix")
})

test_that("a message is shown only once", {
  key <- paste0("test_", as.numeric(Sys.time()))
  expect_message(dnapath:::message_once(key, "hello"), "hello")
  expect_no_message(dnapath:::message_once(key, "hello"))
})

test_that("a missing package is reported once, before the analysis starts", {
  # Forget that the message for run_aracne() was shown, and restore the
  # record afterwards.
  env <- dnapath:::.dnapath_messages
  was_shown <- exists("run_aracne", envir = env, inherits = FALSE)
  if(was_shown) rm("run_aracne", envir = env)
  on.exit({
    if(exists("run_aracne", envir = env, inherits = FALSE))
      rm("run_aracne", envir = env)
    if(was_shown) assign("run_aracne", TRUE, envir = env)
  })
  # Pretend that the package used by run_aracne() is not installed.
  local_mocked_bindings(inference_packages = c(run_aracne = "notARealPackage"),
                        .package = "dnapath")

  # Other methods do not give a message.
  expect_no_message(dnapath:::check_inference_packages(run_corr))
  expect_no_message(dnapath:::check_inference_packages(function(x, ...) x))

  expect_message(dnapath:::check_inference_packages(run_aracne),
                 "`notARealPackage` package must be installed to use run_aracne()",
                 fixed = TRUE)
  # Once shown, the message is not repeated, either up front or by the
  # wrapper itself (which is called twice for every permutation).
  expect_no_message(dnapath:::check_inference_packages(run_aracne))
  expect_false(dnapath:::fallback_message("run_aracne"))
})

test_that("run_pcor_fdr keeps the partial correlations that stand out", {
  set.seed(27)
  n <- 200
  p <- 20
  x <- matrix(rnorm(n * p), nrow = n)
  colnames(x) <- paste0("g", 1:p)
  # Add one strong positive association and one strong negative association.
  x[, 2] <- x[, 1] + rnorm(n, sd = 0.5)
  x[, 4] <- -x[, 3] + rnorm(n, sd = 0.5)
  
  all_scores <- run_pcor(x, ranks = TRUE)
  scores <- run_pcor_fdr(x)
  is_kept <- (scores != 0)[lower.tri(scores)]
  vals <- all_scores[lower.tri(all_scores)]
  
  # Both of the true associations are kept (one in each tail), and the kept
  # values are unchanged from the unfiltered estimates.
  expect_gt(scores[1, 2], 0)
  expect_lt(scores[3, 4], 0)
  expect_equal(scores[1, 2], all_scores[1, 2])
  expect_equal(scores[lower.tri(scores)][is_kept], vals[is_kept])
  expect_equal(scores, t(scores), ignore_attr = TRUE)
  
  # Only a small fraction of edges are kept, and they are the extreme ones:
  # every edge that is kept is further from the center than the typical edge 
  # that is dropped.
  expect_lt(mean(is_kept), 0.1)
  distance <- abs(vals - median(vals))
  expect_gt(min(distance[is_kept]), median(distance[!is_kept]))
  
  # The rule is f / f0 > thrsh, with f0 a normal density fit to the bulk of 
  # the estimates and f a kernel density estimate.
  f0 <- dnorm(vals, median(vals), 1.4826 * median(abs(vals - median(vals))))
  f <- approx(density(vals), xout = vals)$y
  expect_equal(is_kept, f / f0 > 1.5)
  
  # A larger threshold keeps a subset of the edges.
  is_kept_strict <- (run_pcor_fdr(x, thrsh = 20) != 0)[lower.tri(scores)]
  expect_true(all(is_kept[is_kept_strict]))
  expect_lte(sum(is_kept_strict), sum(is_kept))
  expect_true(is_kept_strict[which.max(distance)])
  
  # If most of the estimates are identical, any that differ are kept.
  x_const <- x
  x_const[, 5:p] <- 1
  scores <- run_pcor_fdr(x_const)
  expect_true(all(is.finite(scores)))
  expect_true(scores[1, 2] != 0)
  expect_true(all(scores[5:p, ] == 0))
})
