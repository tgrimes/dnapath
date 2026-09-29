## Resubmission

This package was archived on CRAN on 2025-04-23 because it imported
'SeqNet', which was archived the same day. This submission removes the
dependency entirely:

* 'SeqNet' is no longer listed in Imports or Suggests.
* The one function that used it, `SeqNet::plot_network()` for rendering
  differential networks, is now implemented directly in dnapath
  (`plot_network()` in R/network_plot.R), so there is no remaining
  runtime dependency on 'SeqNet' in any form.

While preparing this resubmission I also fixed two related issues surfaced
by R CMD check:

* Removed `CXX_STD = CXX11` from `src/Makevars` and `src/Makevars.win`
  (obsolete; R now ignores this and defaults to a newer standard anyway).
* Removed `SystemRequirements: C++` from DESCRIPTION (not a valid
  specification; unnecessary given `LinkingTo: Rcpp, RcppArmadillo`).

## Test environments

* Local: Ubuntu 24.04 (R 4.6.1, via Docker), `R CMD check --as-cran`

## R CMD check results

0 errors | 0 warnings | 1 note

* checking compilation flags used ... NOTE
  Compilation used the following non-portable flag(s):
    '-Wdate-time' '-Werror=format-security' '-Wformat'

  This NOTE comes from the check platform's own R build (Ubuntu's default
  hardening flags), not from this package: `checking compilation flags in
  Makevars ... OK` confirms dnapath's own Makevars sets no such flags.

Three Suggested packages ('AnnotationDbi', 'reactome.db', 'biomaRt', all
Bioconductor) were not installed in the local check environment. All code
paths that use them are guarded with `requireNamespace()` and degrade
gracefully; this matches the package's CRAN check history prior to
archival, which also noted 'reactome.db' as unavailable on some check
flavors.

## Downstream dependencies

None. The package has no reverse dependencies (it was archived at the time
of this submission).
