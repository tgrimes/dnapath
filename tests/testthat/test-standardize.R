test_that("genes are standardized within each group", {
  set.seed(1)
  x <- matrix(rnorm(20 * 4, mean = 5), 20, 4,
              dimnames = list(paste0("s", 1:20), paste0("g", 1:4)))
  x[11:20, 1] <- x[11:20, 1] * 3 + 10  # Different mean and SD in group 2.
  x[1:10, 4] <- 2                       # Constant in group 1.
  group_prob <- cbind(rep(1:0, each = 10), rep(0:1, each = 10))

  z <- dnapath:::standardize_groups(x, group_prob)
  expect_equal(dimnames(z), dimnames(x))
  for(rows in list(1:10, 11:20)) {
    expect_equal(unname(colMeans(z[rows, ])), rep(0, 4))
  }
  expect_equal(unname(apply(z[1:10, 1:3], 2, sd)), rep(1, 3))
  expect_equal(unname(apply(z[11:20, ], 2, sd)), rep(1, 4))
  # A gene that is constant within a group is set to zero in that group.
  expect_true(all(z[1:10, 4] == 0))
  # Within each group, the correlations are unchanged.
  expect_equal(cor(z[11:20, ]), cor(x[11:20, ]))
})

test_that("genes are centered by a model when the labels are probabilities", {
  set.seed(2)
  w <- runif(30)
  x <- matrix(rnorm(30 * 3), 30, 3) + outer(w, c(0, 2, -1))
  z <- dnapath:::standardize_groups(x, cbind(w, 1 - w))
  W <- cbind(w, 1 - w)
  # The residuals are orthogonal to the group probabilities.
  expect_equal(unname(crossprod(W, z)), matrix(0, 2, 3), tolerance = 1e-10)
  # The genes are not scaled.
  expect_equal(z, x - W %*% solve(crossprod(W), crossprod(W, x)))

  # If every sample has the same probability, the means cannot be
  # separated, and each gene is centered by its overall mean.
  w_equal <- rep(0.5, 30)
  z <- dnapath:::standardize_groups(x, cbind(w_equal, 1 - w_equal))
  expect_equal(z, sweep(x, 2, colMeans(x)))
})

test_that("standardizing changes only the permutation test", {
  data(psoriasis)
  data(psoriasis_pathways)
  for(method in list(run_pcor, run_corr)) {
    on <- dnapath(psoriasis$expression, psoriasis_pathways[1:4],
                  psoriasis$groups, network_inference = method, n_perm = 10,
                  seed = 1)
    off <- dnapath(psoriasis$expression, psoriasis_pathways[1:4],
                   psoriasis$groups, network_inference = method, n_perm = 10,
                   seed = 1, standardize = FALSE)
    for(i in 1:4) {
      for(field in c("d_pathway", "d_genes", "d_edges", "nw1", "nw2")) {
        expect_equal(on$pathway[[i]][[field]], off$pathway[[i]][[field]],
                     tolerance = 1e-8)
      }
    }
    # The original data are kept for the summaries.
    expect_equal(on$param$x, off$param$x)
    expect_equal(summary(on)$mean_expr1, summary(off)$mean_expr1)
    expect_true(on$param$standardize)
    expect_false(off$param$standardize)
  }
  expect_error(dnapath(psoriasis$expression, psoriasis_pathways[1],
                       psoriasis$groups, standardize = NA),
               "must be either TRUE or FALSE")
})

test_that("a difference in mean expression does not distort the test", {
  # Both groups have the same network, but the mean expression of half of the
  # genes differs between them. Without standardizing, many of the p-values
  # are close to 1; with standardizing, they are spread out as they should be
  # under the null hypothesis.
  p_values <- sapply(1:20, function(r) {
    set.seed(r)
    p <- 8
    x <- matrix(rnorm(60 * p), 60, p) %*% chol(0.5^abs(outer(1:p, 1:p, "-")))
    colnames(x) <- paste0("g", 1:p)
    groups <- rep(c("a", "b"), each = 30)
    x[groups == "b", 1:4] <- x[groups == "b", 1:4] + 3
    sapply(c(TRUE, FALSE), function(standardize) {
      dnapath(x, colnames(x), groups, n_perm = 49, early_stop = FALSE,
              seed = r, standardize = standardize)$pathway$p_value_path
    })
  })
  # (Row 1: standardized; row 2: not standardized.)
  expect_lte(mean(p_values[1, ] >= 0.9), 0.2)
  expect_gte(mean(p_values[2, ] >= 0.9), 0.3)
  expect_gt(mean(p_values[2, ]) - mean(p_values[1, ]), 0.1)
})
