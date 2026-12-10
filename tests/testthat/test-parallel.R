set.seed(40)
n <- 30
p <- 60
x <- matrix(rnorm(n * p), nrow = n, ncol = p)
colnames(x) <- paste0("g", 1:p)
groups <- rep(c("a", "b"), each = n / 2)
# Pathways of different sizes.
pathway_list <- list(a = colnames(x)[1:5], b = colnames(x)[6:30], 
                     c = colnames(x)[20:28], d = colnames(x)[31:60],
                     e = colnames(x)[c(1, 60)])

# A network inference method that uses random numbers. 
noisy_corr <- function(x, weights = NULL, ...) {
  scores <- dnapath::run_corr(x, weights = weights)
  noise <- matrix(stats::rnorm(length(scores), sd = 0.01), nrow = nrow(scores))
  scores + noise + t(noise)
}

test_that("results do not depend on the order of the pathways", {
  results <- dnapath(x, pathway_list, groups, n_perm = 20, seed = 1)
  expect_equal(names(results), names(pathway_list))
  reversed <- dnapath(x, rev(pathway_list), groups, n_perm = 20, seed = 1)
  expect_equal(reversed$pathway[names(pathway_list)], results$pathway)
})

test_that("the seed gives reproducible results with a stochastic method", {
  results1 <- dnapath(x, pathway_list, groups, noisy_corr, n_perm = 10, seed = 5)
  results2 <- dnapath(x, pathway_list, groups, noisy_corr, n_perm = 10, seed = 5)
  expect_equal(results1$pathway, results2$pathway)
  results3 <- dnapath(x, pathway_list, groups, noisy_corr, n_perm = 10, seed = 6)
  expect_false(isTRUE(all.equal(results1$pathway, results3$pathway)))
})

test_that("parallel results match serial results", {
  skip_on_cran()
  skip_on_os("windows")
  serial <- dnapath(x, pathway_list, groups, n_perm = 20, seed = 1)
  parallel <- dnapath(x, pathway_list, groups, n_perm = 20, seed = 1, mc.cores = 2)
  expect_equal(parallel$pathway, serial$pathway)
  
  # Also with a method that uses random numbers.
  serial <- dnapath(x, pathway_list, groups, noisy_corr, n_perm = 10, seed = 5)
  parallel <- dnapath(x, pathway_list, groups, noisy_corr, n_perm = 10, seed = 5, 
                      mc.cores = 2)
  expect_equal(parallel$pathway, serial$pathway)
})

test_that("results from a cluster of R sessions match serial results", {
  skip_on_cran()
  # The workers load the installed package, so this cannot be run on a 
  # development version that is loaded but not installed.
  skip_if(exists(".__DEVTOOLS__", envir = asNamespace("dnapath")))
  old_options <- options(dnapath.use_psock = TRUE)
  on.exit(options(old_options))
  
  serial <- dnapath(x, pathway_list, groups, noisy_corr, n_perm = 10, seed = 5)
  cluster <- dnapath(x, pathway_list, groups, noisy_corr, n_perm = 10, seed = 5, 
                     mc.cores = 2)
  expect_equal(cluster$pathway, serial$pathway)
})

test_that("cluster workers use the library that dnapath was loaded from", {
  skip_on_cran()
  skip_if(exists(".__DEVTOOLS__", envir = asNamespace("dnapath")))
  lib <- dirname(getNamespaceInfo("dnapath", "path"))
  skip_if(normalizePath(lib) == normalizePath(.Library))
  old_options <- options(dnapath.use_psock = TRUE)
  # Start the workers without any library paths from the environment, so
  # that they can only find this copy of dnapath if dnapath() tells them
  # where it is.
  lib_vars <- c("R_LIBS", "R_LIBS_USER", "R_LIBS_SITE")
  old_vars <- Sys.getenv(lib_vars, unset = NA)
  Sys.setenv(R_LIBS = "", R_LIBS_USER = "", R_LIBS_SITE = "")
  on.exit({
    options(old_options)
    for(var in lib_vars) {
      if(is.na(old_vars[[var]])) {
        Sys.unsetenv(var)
      } else {
        do.call(Sys.setenv, stats::setNames(list(old_vars[[var]]), var))
      }
    }
  })

  # The method reports the first library path of the worker it runs in.
  reveal_lib <- function(x, weights = NULL, ...) {
    stop("library: ", .libPaths()[1])
  }
  expect_error(dnapath(x, pathway_list, groups, reveal_lib, n_perm = 2,
                       mc.cores = 2),
               paste0("library: ", normalizePath(lib)), fixed = TRUE)
})

test_that("an error in the network inference method is reported", {
  failing <- function(x, weights = NULL, ...) {
    if(ncol(x) > 20) stop("my method failed")
    dnapath::run_corr(x, weights = weights)
  }
  # The message includes the original error and the pathway it came from.
  # (Pathways "b" and "d" both have more than 20 genes.)
  expect_error(dnapath(x, pathway_list, groups, failing, n_perm = 3),
               'The analysis failed for pathway [24] \\("[bd]"\\): my method failed')
  
  skip_on_cran()
  skip_on_os("windows")
  expect_error(dnapath(x, pathway_list, groups, failing, n_perm = 3, mc.cores = 2),
               "The analysis failed for pathway [24] .*: my method failed")
  expect_no_warning(try(dnapath(x, pathway_list, groups, failing, n_perm = 3, 
                                mc.cores = 2), silent = TRUE))
})
