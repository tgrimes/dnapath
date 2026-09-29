# dnapath

<!-- badges: start -->
[![License: GPL v2](https://img.shields.io/badge/License-GPL%20v2-blue.svg)](https://www.gnu.org/licenses/old-licenses/gpl-2.0.html)
<!-- badges: end -->

`dnapath` integrates known gene regulatory pathway information into the
differential network analysis of gene expression data. It works with any
network inference method (several popular ones are included as `run_*()`
wrappers), and provides `summary()` and `plot()` methods for exploring and
visualizing the results.

This package is a companion to:

> Grimes, T., Potter, S. S., & Datta, S. (2019). Integrating gene regulatory
> pathways into differential network analysis of gene expression data.
> *Scientific Reports*, 9(1), 5479. <https://doi.org/10.1038/s41598-019-41918-3>

See `tgrimes/dnapath_paper` for the code related to the original publication.

## Installation

The development version can be installed directly from GitHub:

```r
# install.packages("remotes")
remotes::install_github("tgrimes/dnapath")
```

## Usage

```r
library(dnapath)

data(meso)
data(p53_pathways)

results <- dnapath(x = meso$gene_expression,
                    pathway_list = p53_pathways,
                    group_labels = meso$groups,
                    n_perm = 100)

summary(results)
plot(results[[1]])
```

See `vignette("introduction_to_dnapath")` for a full walkthrough, and
`vignette("package_data")` for details on the included example datasets.

## Citation

```r
citation("dnapath")
```

## License

GPL-2 | GPL-3
