# dnapath 1.0

## Changes that affect results

P-values and differential connectivity (DC) scores will differ from those of 
earlier versions because of the following fixes.

* **Genes are now standardized within each group before the analysis**
  (new argument `standardize`, TRUE by default). Permuting the group labels
  on the original data tests whether the two groups have the same
  distribution, so differences in a gene's mean expression or variance
  between the groups distort the test of differential connectivity: in
  simulations, a difference in mean expression made the test very
  conservative (pathways with differentially expressed genes lost almost all
  power), and a difference in variance made it liberal. Standardizing within
  groups makes the permutation test compare the groups' correlation
  structures. With group probabilities, genes are centered using a model for
  their mean but not scaled. For methods that depend only on correlations or
  ranks within each group (including the default, `run_pcor()`), the
  estimated networks and DC scores are unchanged; only the p-values change.
  The test is approximate rather than exact after standardizing. Use
  `standardize = FALSE` for the behavior of earlier versions and of Grimes,
  Potter, and Datta (2019). See the new section on standardization in
  `?dnapath`.
* The rows of the expression data were reordered by group but the group labels
  were not, so the two were misaligned unless the input was already sorted by
  group.
* Permutations of the group labels were applied in the wrong direction, which
  restricted which samples could be relabeled. Exhaustive enumeration of the
  permutations (used for small sample sizes) was never reached, and dropped one
  permutation too many for probabilistic group labels.
* `run_corr()` placed correlations on the wrong gene pairs for pathways with
  four or more genes.
* DC scores now follow the definition in Grimes, Potter, and Datta (2019): the
  sum of `|S1 - S2|^lp` is divided by the number of edges before the `1 / lp`
  root is taken, at the pathway, gene, and edge level. Previously the
  normalization had no effect and the root was applied inconsistently. This
  rescales the scores; it does not change p-values.
* The step-down (monotonized) edge p-values were indexed twice.
* `require_dc_genes = TRUE` in `summarize_edges()` and `plot()` used the 
  gene-level p-values of the wrong genes for most edges.
* When `x` is a list of two datasets, samples from the two groups that had 
  identical values for the shared genes were combined into extra rows.
* `run_aracne()`, `run_clr()`, `run_glasso()`, and the other wrappers for
  external methods checked for genes with no variability before subsetting
  onto a group's samples. A gene that varies overall but is constant within
  one group then produced missing values or an error.
* Permutations are now sampled without replacement and never repeat the 
  observed labeling, so results for a given `seed` differ from before.
* `run_pcor_fdr()` applied its threshold in the wrong direction: it kept the 
  partial correlations where the null density was large relative to the 
  density of all estimates. It now keeps those where the density of all 
  estimates exceeds `thrsh` times the null density (a local false discovery 
  rate below `1 / thrsh`), which selects the extreme estimates on both sides.
* With probabilistic group labels, `run_pcor(ranks = TRUE)` (and so 
  `run_pcor_fdr()`, which uses ranks by default) now uses weighted ranks, as 
  `run_corr(method = "spearman")` does. Previously the samples were ranked 
  without their weights. Results for known group labels are unchanged.
* When `run_mrnet()` or `run_glasso()` fell back on `run_corr()` (because 
  `minet` or `huge` was not installed), the group weights were dropped, so
  both groups received the same network.

## Pathways, gene identifiers, and example data

These changes are not backward compatible.

* New `get_pathways()` obtains human pathways from any MSigDB collection
  (Reactome, Hallmark, WikiPathways, Gene Ontology, and others) using the
  `msigdbr` package, as Entrez gene IDs, gene symbols, or Ensembl gene IDs.
  New `read_gmt()` reads gene sets from a GMT file.
* New `map_gene_ids()` maps between gene symbols, Entrez gene IDs, and
  Ensembl gene IDs offline using the `org.Hs.eg.db` package, looking up
  outdated symbols as aliases. `rename_genes(to = "symbol")` now uses it; the
  `species` and `...` arguments of `rename_genes()` were removed and a `from`
  argument was added.
* Removed `get_reactome_pathways()`, `entrez_to_symbol()`, 
  `symbol_to_entrez()`, `get_biomart_mapping()`, `init_mart()`, and
  `format_species_name()`. These relied on `reactome.db` and on live
  `biomaRt` queries, and when those were unavailable they silently returned
  the `p53_pathways` list or a 2019 snapshot of gene symbols instead.
* The example datasets `meso`, `p53_pathways`, and `biomart_hsapiens` were 
  replaced by `psoriasis` (RNA-seq of lesional skin from 92 people with
  psoriasis and normal skin from 82 healthy controls, GEO GSE54456) and
  `psoriasis_pathways` (12 Reactome immune and inflammatory pathways). The
  script that creates them is in `data-raw/`.
* The two vignettes were replaced by a single vignette,
  `vignette("dnapath")`, that walks through a complete analysis of the
  psoriasis data.
* In the pathway summary table, `n_genes` is now the number of the pathway's
  genes that are in the expression data (the genes that were analyzed, which
  is also what `sort(by = "n_genes")` uses); previously it was the size of
  the pathway, which is now reported in a new `pathway_size` column. Printing
  a single pathway also reports any of its genes that are not in the data.
* If none of the genes in `x` are in the pathway list, the error now
  explains that the two may use different types of gene identifiers.

## New features

* Sequential stopping of the permutation test (Besag and Clifford, 1991) is on 
  by default: the permutations for a pathway stop once `n_exceed` (default 10) 
  permuted pathway scores are at least as large as the observed score. See the 
  new `early_stop` and `n_exceed` arguments and `?dnapath`. Pathways that are 
  not stopped have the same p-values as with `early_stop = FALSE`.
* `keep_edges = "completed"` drops the edge-level results of early-stopped 
  pathways to reduce the size of the returned object.
* `mc.cores > 1` now works on Windows (using a cluster of R sessions).
* `seed` now also makes results reproducible for network inference methods 
  that use random numbers, regardless of `mc.cores`.
* `n_perm = 0` skips the permutation test.
* An error in the network inference method now reports which pathway it 
  came from, including when `mc.cores > 1` (which previously gave an 
  unrelated error message).
* Non-finite association scores returned by a network inference method are
  set to zero with a warning.
* `filter_pathways()` returns a 'dnapath_list' with no pathways, instead of
  `NULL`, when no pathways meet the threshold.
* `sort()` places the most significant pathways first when sorting by 
  "p_value", and sorts alphabetically when sorting by "pathway" (which 
  previously had no effect). 

## Performance

* `run_pcor()` and `run_corr()` are computed by code in this package rather 
  than through `corpcor` and `wCorr`; the results are the same and the default 
  analysis is roughly 10 to 25 times faster, before counting early stopping.
* DC scores and the permutation counts for a pathway are computed in a single
  pass in C++.
* Integer expression data (such as counts) is converted to double once.
* `rename_genes()`, combining overlapping Reactome pathways, and stacking
  list input no longer scale with the product of their inputs.

## Other fixes

* `subset()` with negative pathway indices removed the wrong pathways, and
  pathway names containing characters such as "(" gave an error.
* `sort(by = "n_dc")` now uses the same threshold (0.1) as the `n_dc` column 
  of the summary table.
* The message about a missing package for a network inference method is
  shown once per session instead of on every call, including when 
  `mc.cores > 1` (previously each parallel worker could show it again).
* With a cluster of R sessions (on Windows), the workers now load the same 
  copy of dnapath as the main session, including one loaded with 
  `library(dnapath, lib.loc = ...)`. Previously they could fail with 
  `could not find function "dna_pathway"`.
* `get_min_alpha()` accounts for early stopping when given a single pathway.
* A warning is given when genes in the pathway list are missing from one of 
  the two datasets (list input), and when missing values are set to zero.
* Two-level numeric group labels now give the intended error message.
* Combining overlapping pathways (`get_pathways()`, `read_gmt()`) could drop a
  pathway: if A overlapped B and B overlapped C, but A did not overlap C, then
  C and its genes were lost. Chains of overlapping pathways are now combined
  into one pathway.
* `rename_genes()` warns when two genes are given the same name, and
  `rename_genes(to = )` reports how many genes could not be mapped.
  `map_gene_ids()` accepts Ensembl IDs with a version suffix.
* Corrected the `run_genie3()` and `run_pcor_fdr()` examples.
* The `get_networks()` example plotted the same network twice.
* Fixed an author name in `citation("dnapath")`.
* The examples and the vignette that plot now run only if `igraph` (or `ggplot2`, for `plot_pair()`) is installed.

## Dependencies and exports

* `dplyr`, `gtools`, `wCorr`, and `methods` are no longer used. `corpcor`, 
  `ggplot2`, and `igraph` moved from Imports to Suggests (`ggplot2` 
  is needed only for `plot_pair()`, and `igraph` only for plotting networks).
* The package no longer links to `RcppArmadillo`, and does not link against 
  BLAS, LAPACK, or Fortran libraries.
* `d_pathwayC()`, `d_genesC()`, and `d_edgesC()` are internal functions and
  are no longer exported.
* `reactome.db`, `biomaRt`, `curl`, and `readr` are no longer used.
  `msigdbr` (version 24.1.0 or later) and `org.Hs.eg.db` were added to
  Suggests.
* `DESCRIPTION` now has `URL` and `BugReports` fields.
