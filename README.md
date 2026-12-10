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

# Example data: skin from people with psoriasis and from healthy controls,
# and 12 immune pathways. The genes are identified by Entrez gene IDs.
data(psoriasis)
data(psoriasis_pathways)

results <- dnapath(x = psoriasis$expression,
                   pathway_list = psoriasis_pathways,
                   group_labels = psoriasis$groups,
                   n_perm = 100, seed = 1)

summary(results)

# Show gene symbols when looking at the results.
results <- rename_genes(results, gene_mat = psoriasis$genes)
plot(results[[1]])
```

Pathways for your own data can be obtained from MSigDB (Reactome, Hallmark,
WikiPathways, Gene Ontology, and more) with `get_pathways()`, which uses the
`msigdbr` package, or read from any GMT file with `read_gmt()`. Gene
identifiers can be converted with `rename_genes(to = "symbol")`, which uses the
`org.Hs.eg.db` package.

By default, the permutation test for a pathway stops early once it is clear
that the pathway is not significant (sequential Monte Carlo p-values; Besag
and Clifford, 1991), so that most of the computing time is spent on the
pathways that may be significant. Pathways that are not stopped early receive
all `n_perm` permutations and have the same p-values as they would without
early stopping. Set `early_stop = FALSE` to run every permutation for every
pathway; see the "Sequential stopping of the permutation test" section in
`?dnapath` for details. Use `mc.cores` to analyze pathways in parallel.

By default, each gene is standardized within each group before the analysis
(`standardize = TRUE`), so that differences in a gene's average expression or
variability between the groups do not distort the permutation test; the
estimated networks are unchanged. See the "Standardization within groups"
section in `?dnapath`.

See `vignette("dnapath")` for a walkthrough of a complete analysis.

## Citation

```r
citation("dnapath")
```

## License

GPL-2 | GPL-3
