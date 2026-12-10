## Resubmission

This package was archived on CRAN on 2025-04-23 because it imported
'SeqNet', which was archived the same day. 'SeqNet' is no longer listed in
Imports or Suggests; the one function that used it is now implemented in
dnapath (`plot_network()`).

This submission is version 1.0. It is not backward compatible with 0.8:

* Several bugs that affected results were fixed, so p-values and
  differential connectivity scores differ from earlier versions.
* Genes are now standardized within each group before the permutation test
  (new argument `standardize`, TRUE by default), because differences in mean
  expression or variance between the groups distorted the test. The old
  behavior is available with `standardize = FALSE`.
* The functions that relied on 'reactome.db' and live 'biomaRt' queries were
  removed and replaced by `get_pathways()` (using 'msigdbr'), `read_gmt()`,
  and `map_gene_ids()` (using 'org.Hs.eg.db'). Three internal helper functions
  are no longer exported.
* The example datasets were replaced: `meso`, `p53_pathways`, and
  `biomart_hsapiens` by `psoriasis` and `psoriasis_pathways` (public data from
  GEO and MSigDB; the script that creates them is in `data-raw/`, which is
  excluded from the build).
* `filter_pathways()` returns an empty object instead of `NULL` when no
  pathways pass, and the default ordering of `sort()` changed for two options.

See NEWS.md for the full list.

## Dependencies

* The package no longer links to 'RcppArmadillo', and `src/Makevars` and
  `src/Makevars.win` were removed; the compiled code uses only 'Rcpp' and
  does not link against BLAS, LAPACK, or Fortran libraries.
* Imports were reduced to 'Rcpp', 'Rdpack', 'tibble', and base packages.
  'igraph', 'ggplot2', and 'corpcor' moved to Suggests and are used
  conditionally; 'dplyr', 'gtools', 'wCorr' (as an import), 'methods', 'curl',
  'reactome.db', and 'biomaRt' are no longer used.
* 'msigdbr' (CRAN) and 'org.Hs.eg.db' (Bioconductor) are new in Suggests. 'msigdbr'
  downloads the MSigDB data the first time it is used, so it is used only in
  `\donttest{}` examples and in tests that are skipped on CRAN and offline.

## Test environments

* Local: macOS 14.6.1 (aarch64), R 4.5.2, `R CMD check --no-manual`

No other platforms have been checked yet for this version. In particular,
the parallel code path used on Windows (a cluster of R sessions) has only
been exercised on macOS.

## R CMD check results

TO BE FILLED IN after the final check on the submission platforms.

The Suggested packages 'bc3net' and 'GENIE3' were not installed in the local
check environment. All code paths that use them
are guarded with `requireNamespace()`.

## Downstream dependencies

None. The package has no reverse dependencies (it was archived at the time
of this submission).
