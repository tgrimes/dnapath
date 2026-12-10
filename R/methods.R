#' Wrapper for ARACNE method
#' 
#' Conducts co-expression analysis using ARACNE \insertCite{margolin06}{dnapath}. 
#' Uses the implementation from the `minet` package \insertCite{meyer08}{dnapath}.
#' Can be used for the `network_inference` argument in \code{\link{dnapath}}.
#' 
#' @param x A n by p matrix of gene expression data (n samples and p genes).
#' @param weights An optional vector of weights. This is used by `dnapath()` to
#' apply the probabilistic group labels to each observation when estimating the
#' group-specific network.
#' @param estimator Argument is passed into \code{\link[minet]{build.mim}}.
#' @param disc Argument is passed into \code{\link[minet]{build.mim}}.
#' @param nbins Argument is passed into \code{\link[minet]{build.mim}}.
#' @param eps Argument is passed into \code{\link[minet]{aracne}}.
#' @param ... Additional arguments are ignored.
#' @return A p by p matrix of association scores.
#' @references 
#' \insertRef{margolin06}{dnapath}
#' 
#' \insertRef{meyer08}{dnapath}
#' @seealso 
#' \code{\link{run_bc3net}}, \code{\link{run_c3net}},
#' \code{\link{run_clr}}, \code{\link{run_corr}}, \code{\link{run_genie3}}, 
#' \code{\link{run_glasso}}, \code{\link{run_mrnet}},
#' \code{\link{run_pcor}}, and \code{\link{run_silencer}}
#' @export
#' @examples 
#' data(meso)
#' data(p53_pathways)
#' 
#' # To create a short example, we subset on two pathways from the p53 pathway list,
#' # and will only run 5 permutations for significance testing.
#' pathway_list <- p53_pathways[c(8, 13)]
#' n_perm <- 5
#' 
#' # Use this method to perform differential network analysis.
#' # The parameters in run_aracne() can be adjusted using the ... argument.
#' # For example, the 'estimator' parameter can be specified as shown here.
#' results <- dnapath(x = meso$gene_expression,
#'                    pathway_list = pathway_list,
#'                    group_labels = meso$groups,
#'                    n_perm = n_perm,
#'                    network_inference = run_aracne,
#'                    estimator = "spearman")
#' summary(results)
#' 
#' # The group-specific association matrices can be extracted using get_networks().
#' nw_list <- get_networks(results[[1]]) # Get networks for pathway 1.
#' 
#' \donttest{
#' # nw_list has length 2 and contains the inferred networks for the two groups.
#' # The gene names are the Entrezgene IDs from the original expression dataset.
#' # Renaming the genes in the dnapath results to rename those in the networks.
#' # NOTE: The temporary directory, tempdir(), is used in this example. In practice,
#' #       this argument can be removed or changed to an existing directory
#' results <- rename_genes(results, to = "symbol", species = "human",
#'                         dir_save = tempdir())
#' nw_list <- get_networks(results[[1]]) # The genes (columns) will have new names.
#' 
#' # (Optional) Plot the network (based on igraph plotting).
#' # First rename entrezgene IDs into gene symbols.
#' if(requireNamespace("igraph", quietly = TRUE)) plot_network(nw_list[[1]])
#' }
run_aracne <- function(x, weights = NULL, estimator = "spearman", disc = "none", 
                       nbins = NULL, eps = 0, ...) {
  if(!requireNamespace("minet", quietly = TRUE)) {
    fallback_message("run_aracne")
    return(run_corr(x, weights = weights, ...))
  } else {
    p <- ncol(x)
    scores <- matrix(0, nrow = p, ncol = p)
    # Subset rows onto the samples in this group. (This method does not use
    # weights, so samples with a weight of at least 0.5 are used.)
    gene_names <- colnames(x)
    x <- as.matrix(x)[get_sample_index(weights, nrow(x)), , drop = FALSE]
    # Index the genes that have variability in their expression. This is 
    # done after subsetting the rows, since a gene can vary across all of the
    # samples and still be constant within one group.
    index <- variable_colsC(x)
    # If only 1 or fewer genes have variability, no network can be estimated.
    if(length(index) <= 1) 
      return(scores)
    x <- x[, index, drop = FALSE]
    
    mim <- minet::build.mim(x, estimator = estimator, disc = disc, nbins = nbins)
    scores[index, index] <- minet::aracne(mim, eps = eps)
    
    colnames(scores) <- gene_names
    rownames(scores) <- NULL
    
    return(scores) 
  }
}

#' Wrapper for BC3Net method
#' 
#' Conducts co-expression analysis using BC3Net \insertCite{matos12}{dnapath}. 
#' Uses the implementation from the `bc3net` package \insertCite{bc3net}{dnapath}.
#' Can be used for the `network_inference` argument in \code{\link{dnapath}}.
#' 
#' @param x A n by p matrix of gene expression data (n samples and p genes).
#' @param weights An optional vector of weights. This is used by `dnapath()` to
#' apply the probabilistic group labels to each observation when estimating the
#' group-specific network.
#' @param boot Argument is passed into \code{\link[bc3net]{bc3net}}.
#' @param estimator Argument is passed into \code{\link[bc3net]{bc3net}}.
#' @param disc Argument is passed into \code{\link[bc3net]{bc3net}}.
#' @param mtc1 Argument is passed into \code{\link[bc3net]{bc3net}}.
#' @param adj1 Argument is passed into \code{\link[bc3net]{bc3net}}.
#' @param alpha1 Argument is passed into \code{\link[bc3net]{bc3net}}.
#' @param mtc2 Argument is passed into \code{\link[bc3net]{bc3net}}.
#' @param adj2 Argument is passed into \code{\link[bc3net]{bc3net}}.
#' @param alpha2 Argument is passed into \code{\link[bc3net]{bc3net}}.
#' @param ... Additional arguments are ignored.
#' @return A p by p matrix of association scores.
#' @references 
#' \insertRef{matos12}{dnapath}
#' 
#' \insertRef{bc3net}{dnapath}
#' @seealso 
#' \code{\link{run_aracne}}, \code{\link{run_c3net}},
#' \code{\link{run_clr}}, \code{\link{run_corr}}, \code{\link{run_genie3}}, 
#' \code{\link{run_glasso}}, \code{\link{run_mrnet}},
#' \code{\link{run_pcor}}, and \code{\link{run_silencer}}
#' @export
#' @examples 
#' data(meso)
#' data(p53_pathways)
#' 
#' # To create a short example, we subset on one pathway from the p53 pathway list,
#' # and will only run 1 permutation for significance testing.
#' pathway_list <- p53_pathways[13]
#' n_perm <- 1
#' 
#' # Use this method to perform differential network analysis.
#' # The parameters in run_bc3net() can be adjusted using the ... argument.
#' # For example, the 'estimator' and 'boot' parameter can be specified as shown here.
#' results <- dnapath(x = meso$gene_expression,
#'                    pathway_list = pathway_list,
#'                    group_labels = meso$groups,
#'                    n_perm = n_perm,
#'                    network_inference = run_bc3net,
#'                    boot = 10,
#'                    estimator = "pearson",
#'                    mtc1 = FALSE,
#'                    mtc2 = FALSE)
#' summary(results)
#' 
#' # The group-specific association matrices can be extracted using get_networks().
#' nw_list <- get_networks(results) # Get networks for pathway 1.
#' 
#' \donttest{
#' # nw_list has length 2 and contains the inferred networks for the two groups.
#' # The gene names are the Entrezgene IDs from the original expression dataset.
#' # Renaming the genes in the dnapath results to rename those in the networks.
#' # NOTE: The temporary directory, tempdir(), is used in this example. In practice,
#' #       this argument can be removed or changed to an existing directory
#' results <- rename_genes(results, to = "symbol", species = "human",
#'                         dir_save = tempdir())
#' nw_list <- get_networks(results) # The genes (columns) will have new names.
#' 
#' # (Optional) Plot the network (based on igraph plotting).
#' # First rename entrezgene IDs into gene symbols.
#' if(requireNamespace("igraph", quietly = TRUE)) plot_network(nw_list[[1]])
#' }
run_bc3net <- function(x, weights = NULL, boot = 100, estimator = "spearman", 
                       disc = "equalwidth", 
                       mtc1 = TRUE, adj1 = "bonferroni", alpha1 = 0.05, 
                       mtc2 = TRUE, adj2 = "bonferroni", alpha2 = 0.05, ...) {
  if(!requireNamespace("bc3net", quietly = TRUE)) {
    fallback_message("run_bc3net")
    return(run_corr(x, weights = weights, ...))
  } else {
    p <- ncol(x)
    scores <- matrix(0, nrow = p, ncol = p)
    # Subset rows onto the samples in this group. (This method does not use
    # weights, so samples with a weight of at least 0.5 are used.)
    gene_names <- colnames(x)
    x <- as.matrix(x)[get_sample_index(weights, nrow(x)), , drop = FALSE]
    # Index the genes that have variability in their expression. This is 
    # done after subsetting the rows, since a gene can vary across all of the
    # samples and still be constant within one group.
    index <- variable_colsC(x)
    # If only 1 or fewer genes have variability, no network can be estimated.
    if(length(index) <= 1) 
      return(scores)
    x <- x[, index, drop = FALSE]
    
    scores[index, index] <- bc3net::bc3net(t(x), 
                                           boot = boot,
                                           estimator = estimator,
                                           disc = disc,
                                           mtc1 = mtc1,
                                           adj1 = adj1,
                                           alpha1 = alpha1,
                                           mtc2 = mtc2,
                                           adj2 = adj2,
                                           alpha2 = alpha2,
                                           igraph = FALSE)
    
    colnames(scores) <- gene_names
    rownames(scores) <- NULL
    
    return(scores) 
  }
}


#' Wrapper for C3Net method
#' 
#' Conducts co-expression analysis using C3Net \insertCite{altay10}{dnapath}. 
#' Uses the implementation from the `bc3net` package \insertCite{bc3net}{dnapath}.
#' Can be used for the `network_inference` argument in \code{\link{dnapath}}.
#' 
#' @param x A n by p matrix of gene expression data (n samples and p genes).
#' @param weights An optional vector of weights. This is used by `dnapath()` to
#' apply the probabilistic group labels to each observation when estimating the
#' group-specific network.
#' @param estimator Argument is passed into \code{\link[bc3net]{c3mtc}}.
#' @param disc Argument is passed into \code{\link[bc3net]{c3mtc}}.
#' @param mtc Argument is passed into \code{\link[bc3net]{c3mtc}}.
#' @param adj Argument is passed into \code{\link[bc3net]{c3mtc}}.
#' @param alpha Argument is passed into \code{\link[bc3net]{c3mtc}}.
#' @param ... Additional arguments are ignored.
#' @return A p by p matrix of association scores.
#' @references 
#' \insertRef{altay10}{dnapath}
#' 
#' \insertRef{bc3net}{dnapath}
#' @seealso 
#' \code{\link{run_aracne}}, 
#' \code{\link{run_bc3net}}, 
#' \code{\link{run_clr}}, \code{\link{run_corr}}, \code{\link{run_genie3}}, 
#' \code{\link{run_glasso}}, \code{\link{run_mrnet}},
#' \code{\link{run_pcor}}, and \code{\link{run_silencer}}
#' @export
#' @examples 
#' data(meso)
#' data(p53_pathways)
#' 
#' # To create a short example, we subset on one pathway from the p53 pathway list,
#' # and will only run 1 permutation for significance testing.
#' pathway_list <- p53_pathways[13]
#' n_perm <- 1
#' 
#' # Use this method to perform differential network analysis.
#' # The parameters in run_c3net() can be adjusted using the ... argument.
#' # For example, the 'estimator' parameter can be specified as shown here.
#' results <- dnapath(x = meso$gene_expression,
#'                    pathway_list = pathway_list,
#'                    group_labels = meso$groups,
#'                    n_perm = n_perm,
#'                    network_inference = run_c3net,
#'                    estimator = "pearson",
#'                    mtc = FALSE)
#' summary(results)
#' 
#' # The group-specific association matrices can be extracted using get_networks().
#' nw_list <- get_networks(results) # Get networks for the pathway.
#' 
#' \donttest{
#' # nw_list has length 2 and contains the inferred networks for the two groups.
#' # The gene names are the Entrezgene IDs from the original expression dataset.
#' # Renaming the genes in the dnapath results to rename those in the networks.
#' # NOTE: The temporary directory, tempdir(), is used in this example. In practice,
#' #       this argument can be removed or changed to an existing directory
#' results <- rename_genes(results, to = "symbol", species = "human",
#'                         dir_save = tempdir())
#' nw_list <- get_networks(results) # The genes (columns) will have new names.
#' 
#' # (Optional) Plot the network (based on igraph plotting).
#' # First rename entrezgene IDs into gene symbols.
#' if(requireNamespace("igraph", quietly = TRUE)) plot_network(nw_list[[1]])
#' }
run_c3net <- function(x, weights = NULL, estimator = "spearman",  
                      disc = "equalwidth", mtc = TRUE, 
                      adj = "bonferroni", alpha = 0.05, ...) {
  if(!requireNamespace("bc3net", quietly = TRUE)) {
    fallback_message("run_c3net")
    return(run_corr(x, weights = weights, ...))
  } else {
    p <- ncol(x)
    scores <- matrix(0, nrow = p, ncol = p)
    # Subset rows onto the samples in this group. (This method does not use
    # weights, so samples with a weight of at least 0.5 are used.)
    gene_names <- colnames(x)
    x <- as.matrix(x)[get_sample_index(weights, nrow(x)), , drop = FALSE]
    # Index the genes that have variability in their expression. This is 
    # done after subsetting the rows, since a gene can vary across all of the
    # samples and still be constant within one group.
    index <- variable_colsC(x)
    # If only 1 or fewer genes have variability, no network can be estimated.
    if(length(index) <= 1) 
      return(scores)
    x <- x[, index, drop = FALSE]
    
    scores[index, index] <- bc3net::c3mtc(t(x), 
                                          mtc = mtc,
                                          adj = adj,
                                          alpha = alpha, 
                                          estimator = estimator, 
                                          disc = disc,
                                          igraph = FALSE)
    
    colnames(scores) <- gene_names
    rownames(scores) <- NULL
    
    return(scores) 
  }
}


#' Wrapper for CLR method
#' 
#' Conducts co-expression analysis using CLR \insertCite{faith07}{dnapath}. 
#' Uses the implementation from the `minet` package \insertCite{meyer08}{dnapath}.
#' Can be used for the `network_inference` argument in \code{\link{dnapath}}.
#' 
#' @param x A n by p matrix of gene expression data (n samples and p genes).
#' @param weights An optional vector of weights. This is used by `dnapath()` to
#' apply the probabilistic group labels to each observation when estimating the
#' group-specific network.
#' @param estimator Argument is passed into \code{\link[minet]{build.mim}}.
#' @param ... Additional arguments are ignored.
#' @return A p by p matrix of association scores.
#' @references 
#' \insertRef{faith07}{dnapath}
#' 
#' \insertRef{meyer08}{dnapath}
#' @seealso 
#' \code{\link{run_aracne}}, 
#' \code{\link{run_bc3net}}, \code{\link{run_c3net}}, \code{\link{run_corr}}, 
#' \code{\link{run_genie3}}, \code{\link{run_glasso}}, \code{\link{run_mrnet}},
#' \code{\link{run_pcor}}, and \code{\link{run_silencer}}
#' @export
#' @examples 
#' data(meso)
#' data(p53_pathways)
#' 
#' # To create a short example, we subset on two pathways from the p53 pathway list,
#' # and will only run 5 permutations for significance testing.
#' pathway_list <- p53_pathways[c(8, 13)]
#' n_perm <- 5
#' 
#' # Use this method to perform differential network analysis.
#' # The parameters in run_clr() can be adjusted using the ... argument.
#' # For example, the 'estimator' paramter can be specified as shown here.
#' results <- dnapath(x = meso$gene_expression,
#'                    pathway_list = pathway_list,
#'                    group_labels = meso$groups,
#'                    n_perm = n_perm,
#'                    network_inference = run_clr,
#'                    estimator = "spearman")
#' summary(results)
#' 
#' # The group-specific association matrices can be extracted using get_networks().
#' nw_list <- get_networks(results[[1]]) # Get networks for pathway 1.
#' 
#' \donttest{
#' # nw_list has length 2 and contains the inferred networks for the two groups.
#' # The gene names are the Entrezgene IDs from the original expression dataset.
#' # Renaming the genes in the dnapath results to rename those in the networks.
#' # NOTE: The temporary directory, tempdir(), is used in this example. In practice,
#' #       this argument can be removed or changed to an existing directory
#' results <- rename_genes(results, to = "symbol", species = "human",
#'                         dir_save = tempdir())
#' nw_list <- get_networks(results[[1]]) # The genes (columns) will have new names.
#' 
#' # (Optional) Plot the network (based on igraph plotting).
#' # First rename entrezgene IDs into gene symbols.
#' if(requireNamespace("igraph", quietly = TRUE)) plot_network(nw_list[[1]])
#' }
run_clr <- function(x, weights = NULL, estimator = "spearman", ...) {
  if(!requireNamespace("minet", quietly = TRUE)) {
    fallback_message("run_clr")
    return(run_corr(x, weights = weights, ...))
  } else {
    p <- ncol(x)
    scores <- matrix(0, nrow = p, ncol = p)
    # Subset rows onto the samples in this group. (This method does not use
    # weights, so samples with a weight of at least 0.5 are used.)
    gene_names <- colnames(x)
    x <- as.matrix(x)[get_sample_index(weights, nrow(x)), , drop = FALSE]
    # Index the genes that have variability in their expression. This is 
    # done after subsetting the rows, since a gene can vary across all of the
    # samples and still be constant within one group.
    index <- variable_colsC(x)
    # If only 1 or fewer genes have variability, no network can be estimated.
    if(length(index) <= 1) 
      return(scores)
    x <- x[, index, drop = FALSE]
    
    mim <- minet::build.mim(x, estimator = estimator)
    scores[index, index] <- minet::clr(mim)
    
    colnames(scores) <- gene_names
    rownames(scores) <- NULL
    
    return(scores) 
  }
}


#' Wrapper for correlation co-expression
#' 
#' Conducts co-expression analysis using correlation for association measure.
#' Can be used for the `network_inference` argument in \code{\link{dnapath}}.
#' 
#' If the weights are all 0 or 1 (known group labels), the usual correlation
#' is computed on the samples with weight 1. Otherwise (probabilistic group 
#' labels), the weighted correlation is computed: the weighted Pearson 
#' correlation of two genes is their weighted covariance divided by the 
#' product of their weighted standard deviations, and the weighted Spearman 
#' correlation is the weighted Pearson correlation of the weighted ranks. 
#' 
#' @param x A n by p matrix of gene expression data (n samples and p genes).
#' @param weights An optional vector of weights. This is used by `dnapath()` to
#' apply the probabilistic group labels to each observation when estimating the
#' group-specific network.
#' @param threshold Cutoff for significant associations. If NULL, all correlations
#' are returned. Otherwise, correlations of magnitude at or below this threshold are 
#' set to zero.
#' @param method Argument is passed into \code{\link[stats]{cor}}. Should be one
#' of "pearson" or "spearman".
#' @param ... Additional arguments are ignored.
#' @return A p by p matrix of association scores.
#' @seealso 
#' \code{\link{run_aracne}}, 
#' \code{\link{run_bc3net}}, \code{\link{run_c3net}},
#' \code{\link{run_clr}}, \code{\link{run_genie3}}, 
#' \code{\link{run_glasso}}, \code{\link{run_mrnet}},
#' \code{\link{run_pcor}}, and \code{\link{run_silencer}}
#' @export
#' @examples 
#' data(meso)
#' data(p53_pathways)
#' 
#' # To create a short example, we subset on two pathways from the p53 pathway list,
#' # and will only run 5 permutations for significance testing.
#' pathway_list <- p53_pathways[c(8, 13)]
#' n_perm <- 5
#' 
#' # Use this method to perform differential network analysis.
#' # The parameters in run_corr() can be adjusted using the ... argument.
#' # For example, the 'method' parameter can be specified as shown here.
#' results <- dnapath(x = meso$gene_expression,
#'                    pathway_list = pathway_list,
#'                    group_labels = meso$groups,
#'                    n_perm = n_perm,
#'                    network_inference = run_corr,
#'                    method = "spearman")
#' summary(results)
#' 
#' # The group-specific association matrices can be extracted using get_networks().
#' nw_list <- get_networks(results[[1]]) # Get networks for pathway 1.
#' 
#' \donttest{
#' # nw_list has length 2 and contains the inferred networks for the two groups.
#' # The gene names are the Entrezgene IDs from the original expression dataset.
#' # Renaming the genes in the dnapath results to rename those in the networks.
#' # NOTE: The temporary directory, tempdir(), is used in this example. In practice,
#' #       this argument can be removed or changed to an existing directory
#' results <- rename_genes(results, to = "symbol", species = "human",
#'                         dir_save = tempdir())
#' nw_list <- get_networks(results[[1]]) # The genes (columns) will have new names.
#' 
#' # (Optional) Plot the network (based on igraph plotting).
#' # First rename entrezgene IDs into gene symbols.
#' if(requireNamespace("igraph", quietly = TRUE)) plot_network(nw_list[[1]])
#' }
run_corr <- function(x, weights = NULL, threshold = NULL, 
                     method = c("pearson", "spearman"), ...) {
  method <- tolower(method[1])
  if(!(method %in% c("pearson", "spearman"))) {
    stop('method should be one of c("pearson", "spearman").')
  }
  x <- as.matrix(x)
  p <- ncol(x)
  # Index the genes that have variability in their expression. 
  index <- variable_colsC(x)
  # If only 1 or fewer genes have variability, no network can be estimated.
  if(length(index) <= 1) 
    return(matrix(0, nrow = p, ncol = p))
  
  # If the weights are all 0 or 1 (known group labels), the usual correlation
  # is computed on the samples with a weight of 1. Otherwise, all samples are 
  # used along with their weights.
  index_rows <- get_sample_index(weights, nrow(x), soft = "keep")
  if(is.null(weights)) {
    weights <- rep(1, length(index_rows))
  } else {
    weights <- weights[index_rows]
  }
  
  # The full correlation matrix is computed in one call. Genes that are 
  # constant within the samples used are given correlations of zero.
  if(method == "spearman") {
    # The Spearman correlation is the Pearson correlation of the ranks.
    x_ranks <- apply(x[index_rows, index, drop = FALSE], 2, weighted_rank, 
                     weights = weights)
    scores <- cor_weightedC(x_ranks, weights, integer(0), integer(0))
  } else {
    if(!is.double(x)) {
      storage.mode(x) <- "double"
    }
    # The rows and columns to use are passed along as indices so that no 
    # copies of `x` are needed.
    scores <- cor_weightedC(x, weights, index_rows, index)
  }
  
  # Note: this function is called twice for every permutation, so the steps 
  # below are written to avoid making extra copies of the matrix of scores.
  if(length(index) < p) {
    # Some genes were removed; fill in zeroes for them.
    scores <- embed_scores(scores, index, p)
  }
  
  if(!is.null(threshold)) {
    scores[abs(scores) <= threshold] <- 0
  }
  
  if(!is.null(colnames(x))) {
    dimnames(scores) <- list(NULL, colnames(x))
  }
  
  return(scores)
}

#' Weighted ranks
#' 
#' Computes the ranks of a vector when each observation carries a weight. The 
#' rank of an observation is the total weight of all smaller observations plus 
#' the midpoint of the weight shared by observations that are tied with it. 
#' If all weights are equal to 1, this reduces to the usual average rank.
#' 
#' @param x A numeric vector.
#' @param weights A vector of non-negative weights, the same length as `x`.
#' @return A vector of weighted ranks.
#' @keywords internal
weighted_rank <- function(x, weights) {
  n <- length(x)
  ord <- order(x)
  x_sorted <- x[ord]
  # Label each group of tied values.
  ties <- cumsum(c(TRUE, x_sorted[-1] != x_sorted[-n]))
  weight_tied <- as.numeric(rowsum(weights[ord], ties, reorder = FALSE))
  weight_below <- cumsum(weight_tied) - weight_tied
  ranks <- numeric(n)
  ranks[ord] <- (weight_below + 1 + (weight_tied - 1) / 2)[ties]
  return(ranks)
}



#' Wrapper for GENIE3 method
#' 
#' Conducts co-expression analysis using GENIE3 \insertCite{huynhthu10}{dnapath}. 
#' Uses the implementation from the `GENIE3` package.
#' Can be used for the `network_inference` argument in \code{\link{dnapath}}.
#' 
#' @param x A n by p matrix of gene expression data (n samples and p genes).
#' @param nTrees Argument is passed into \code{\link[GENIE3]{GENIE3}}. 
#' @param weights An optional vector of weights. This is used by `dnapath()` to
#' apply the probabilistic group labels to each observation when estimating the
#' group-specific network.
#' @param ... Additional arguments are ignored.
#' @return A p by p matrix of association scores.
#' @references 
#' \insertRef{huynhthu10}{dnapath}
#' @seealso 
#' \code{\link{run_aracne}}, 
#' \code{\link{run_bc3net}}, \code{\link{run_c3net}},
#' \code{\link{run_clr}}, \code{\link{run_corr}},
#' \code{\link{run_glasso}}, \code{\link{run_mrnet}},
#' \code{\link{run_pcor}}, and \code{\link{run_silencer}}
#' @export
#' @examples 
#' if(requireNamespace("GENIE3", quietly = TRUE)) {
#' data(meso)
#' data(p53_pathways)
#' 
#' # To create a short example, we subset on two pathways from the p53 pathway list,
#' # and will only run 5 permutations for significance testing.
#' pathway_list <- p53_pathways[c(8, 13)]
#' n_perm <- 5
#' 
#' # Use this method to perform differential network analysis.
#' # The parameters in run_genie3() can be adjusted using the ... argument.
#' # For example, the 'nTrees' parameter can be specified as shown here.
#' results <- dnapath(x = meso$gene_expression,
#'                    pathway_list = pathway_list,
#'                    group_labels = meso$groups,
#'                    n_perm = n_perm,
#'                    network_inference = run_genie3,
#'                    nTrees = 100)
#' summary(results)
#' 
#' # The group-specific association matrices can be extracted using get_networks().
#' nw_list <- get_networks(results[[1]]) # Get networks for pathway 1.
#' 
#' }
#' 
#' \donttest{
#' if(requireNamespace("GENIE3", quietly = TRUE)) {
#' # nw_list has length 2 and contains the inferred networks for the two groups.
#' # The gene names are the Entrezgene IDs from the original expression dataset.
#' # Renaming the genes in the dnapath results to rename those in the networks.
#' # NOTE: The temporary directory, tempdir(), is used in this example. In practice,
#' #       this argument can be removed or changed to an existing directory
#' results <- rename_genes(results, to = "symbol", species = "human",
#'                         dir_save = tempdir())
#' nw_list <- get_networks(results[[1]]) # The genes (columns) will have new names.
#' 
#' # (Optional) Plot the network (based on igraph plotting).
#' # First rename entrezgene IDs into gene symbols.
#' if(requireNamespace("igraph", quietly = TRUE)) plot_network(nw_list[[1]])
#' }
#' }
run_genie3 <- function(x, weights = NULL, nTrees = 200, ...) {
  if(!requireNamespace("GENIE3", quietly = TRUE)) {
    fallback_message("run_genie3")
    return(run_corr(x, weights = weights, ...))
  } else {
    p <- ncol(x)
    scores <- matrix(0, nrow = p, ncol = p)
    # Subset rows onto the samples in this group. (This method does not use
    # weights, so samples with a weight of at least 0.5 are used.)
    gene_names <- colnames(x)
    x <- as.matrix(x)[get_sample_index(weights, nrow(x)), , drop = FALSE]
    # Index the genes that have variability in their expression. This is 
    # done after subsetting the rows, since a gene can vary across all of the
    # samples and still be constant within one group.
    index <- variable_colsC(x)
    # If only 1 or fewer genes have variability, no network can be estimated.
    if(length(index) <= 1) 
      return(scores)
    x <- x[, index, drop = FALSE]
    
    mat <- GENIE3::GENIE3(t(x), nTrees = nTrees)
    
    # GENIE3 rearranges columns of x; need to put back in original order.
    genes <- colnames(mat)
    orig_index <- match(colnames(x), genes)
    mat <- mat[orig_index, orig_index]
    
    scores[index, index] <- mat
    
    # Symmetrize the associations.
    scores <- 0.5 * (scores + t(scores))
    
    colnames(scores) <- gene_names
    rownames(scores) <- NULL
    
    return(scores)
  }
}



#' Wrapper for glasso method
#' 
#' Conducts co-expression analysis using glasso \insertCite{friedman18}{dnapath}. 
#' Uses the implementation from the `huge` package \insertCite{huge}{dnapath}.
#' Can be used for the `network_inference` argument in \code{\link{dnapath}}.
#' 
#' @param x A n by p matrix of gene expression data (n samples and p genes).
#' @param method Argument is passed into \code{\link[huge]{huge}}.
#' @param criterion Argument is passed into \code{\link[huge]{huge.select}}.
#' @param verbose Argument is passed into \code{\link[huge]{huge}} and 
#' \code{\link[huge]{huge.select}}
#' @param weights An optional vector of weights. This is used by `dnapath()` to
#' apply the probabilistic group labels to each observation when estimating the
#' group-specific network.
#' @param ... Additional arguments are ignored.
#' @return A p by p matrix of association scores.
#' @references 
#' \insertRef{friedman18}{dnapath}
#' 
#' \insertRef{huge}{dnapath}
#' @seealso 
#' \code{\link{run_aracne}}, 
#' \code{\link{run_bc3net}}, \code{\link{run_c3net}},
#' \code{\link{run_clr}}, \code{\link{run_corr}}, 
#' \code{\link{run_genie3}}, \code{\link{run_mrnet}},
#' \code{\link{run_pcor}}, and \code{\link{run_silencer}}
#' @export
#' @examples 
#' data(meso)
#' data(p53_pathways)
#' 
#' # To create a short example, we subset on one pathway from the p53 pathway list,
#' # and will only run 1 permutation for significance testing.
#' pathway_list <- p53_pathways[13]
#' n_perm <- 1
#' 
#' # Use this method to perform differential network analysis.
#' # The parameters in run_glasso() can be adjusted using the ... argument.
#' # For example, the 'criterion' parameter can be specified as shown here.
#' results <- dnapath(x = meso$gene_expression,
#'                    pathway_list = pathway_list,
#'                    group_labels = meso$groups,
#'                    n_perm = n_perm,
#'                    network_inference = run_glasso,
#'                    criterion = "ric")
#' summary(results)
#' 
#' # The group-specific association matrices can be extracted using get_networks().
#' nw_list <- get_networks(results) # Get networks for pathway 1.
#' 
#' \donttest{
#' # nw_list has length 2 and contains the inferred networks for the two groups.
#' # The gene names are the Entrezgene IDs from the original expression dataset.
#' # Renaming the genes in the dnapath results to rename those in the networks.
#' # NOTE: The temporary directory, tempdir(), is used in this example. In practice,
#' #       this argument can be removed or changed to an existing directory
#' results <- rename_genes(results, to = "symbol", species = "human",
#'                         dir_save = tempdir())
#' nw_list <- get_networks(results) # The genes (columns) will have new names.
#' 
#' # (Optional) Plot the network (based on igraph plotting).
#' # First rename entrezgene IDs into gene symbols.
#' if(requireNamespace("igraph", quietly = TRUE)) plot_network(nw_list[[1]])
#' }
run_glasso <- function(x, 
                       method = c("glasso", "mb", "ct"), 
                       criterion = c("ric", "stars"), 
                       verbose = FALSE, weights = NULL, ...) {
  if(!requireNamespace("huge", quietly = TRUE)) {
    fallback_message("run_glasso")
    return(run_corr(x, weights = weights, method = "pearson", ...))
  } else {
    method <- tolower(method[1])
    criterion <- tolower(criterion[1])
    if(!(method %in% c("mb", "glasso", "ct"))) {
      stop('method should be one of "mb", "glasso", or "ct".')
    }
    if(criterion != "ric" & criterion != "stars") {
      stop("criterion must be either \"ric\" or \"stars\".")
    }
    
    p <- ncol(x)
    scores <- matrix(0, nrow = p, ncol = p)
    # Subset rows onto the samples in this group. (This method does not use
    # weights, so samples with a weight of at least 0.5 are used.)
    gene_names <- colnames(x)
    x <- as.matrix(x)[get_sample_index(weights, nrow(x)), , drop = FALSE]
    # Index the genes that have variability in their expression. This is 
    # done after subsetting the rows, since a gene can vary across all of the
    # samples and still be constant within one group.
    index <- variable_colsC(x)
    # If only 1 or fewer genes have variability, no network can be estimated.
    if(length(index) <= 1) 
      return(scores)
    x <- x[, index, drop = FALSE]
    
    # Use unsigned to treat positive and negative associations equally.
    x_huge <- huge::huge(x, method = method, verbose = verbose)
    result <- huge::huge.select(x_huge, criterion = criterion, verbose = verbose)
    
    # Choose largest lambda at or below the optimal value.
    index_lambda <- which(result$lambda <= result$opt.lambda)[1]
    if(is.na(index_lambda)) {
      # If no lambdas were smaller than optimal value, choose the smallest.
      index_lambda <- 1
    }
    
    if(verbose) {
      cat("Optimal lambda:", result$opt.lambda, "\n")
    }
    
    mat <- as.matrix(x_huge$icov[[index_lambda]])
    mat <- cov2cor(mat)
    diag(mat) <- 0
    mat <- (mat + t(mat)) / 2
    
    scores[index, index] <- mat
    colnames(scores) <- gene_names
    
    return(scores)
  }
}


#' Wrapper for MRNET method
#' 
#' Conducts co-expression analysis using MRNET \insertCite{meyer07}{dnapath}. 
#' Uses the implementation from the `minet` package \insertCite{meyer08}{dnapath}.
#' Can be used for the `network_inference` argument in \code{\link{dnapath}}.
#' 
#' @param x A n by p matrix of gene expression data (n samples and p genes).
#' @param estimator Argument is passed into \code{\link[minet]{build.mim}}.
#' @param weights An optional vector of weights. This is used by `dnapath()` to
#' apply the probabilistic group labels to each observation when estimating the
#' group-specific network.
#' @param ... Additional arguments are ignored.
#' @return A p by p matrix of association scores.
#' @references 
#' \insertRef{meyer07}{dnapath}
#' 
#' \insertRef{meyer08}{dnapath}
#' @seealso 
#' \code{\link{run_aracne}}, 
#' \code{\link{run_bc3net}}, \code{\link{run_c3net}},
#' \code{\link{run_clr}}, \code{\link{run_corr}}, 
#' \code{\link{run_genie3}}, \code{\link{run_glasso}}, 
#' \code{\link{run_pcor}}, and \code{\link{run_silencer}}
#' @export
#' @examples 
#' data(meso)
#' data(p53_pathways)
#' 
#' # To create a short example, we subset on two pathways from the p53 pathway list,
#' # and will only run 3 permutations for significance testing.
#' pathway_list <- p53_pathways[c(8, 13)]
#' n_perm <- 3
#' 
#' # Use this method to perform differential network analysis.
#' # The parameters in run_mrnet() can be adjusted using the ... argument.
#' # For example, the 'estimator' parameter can be specified as shown here.
#' results <- dnapath(x = meso$gene_expression,
#'                    pathway_list = pathway_list,
#'                    group_labels = meso$groups,
#'                    n_perm = n_perm,
#'                    network_inference = run_mrnet,
#'                    estimator = "spearman")
#' summary(results)
#' 
#' # The group-specific association matrices can be extracted using get_networks().
#' nw_list <- get_networks(results[[1]]) # Get networks for pathway 1.
#' 
#' \donttest{
#' # nw_list has length 2 and contains the inferred networks for the two groups.
#' # The gene names are the Entrezgene IDs from the original expression dataset.
#' # Renaming the genes in the dnapath results to rename those in the networks.
#' # NOTE: The temporary directory, tempdir(), is used in this example. In practice,
#' #       this argument can be removed or changed to an existing directory
#' results <- rename_genes(results, to = "symbol", species = "human",
#'                         dir_save = tempdir())
#' nw_list <- get_networks(results[[1]]) # The genes (columns) will have new names.
#' 
#' # (Optional) Plot the network (based on igraph plotting).
#' # First rename entrezgene IDs into gene symbols.
#' if(requireNamespace("igraph", quietly = TRUE)) plot_network(nw_list[[1]])
#' }
run_mrnet <- function(x, estimator = "spearman", weights = NULL, ...) {
  if(!requireNamespace("minet", quietly = TRUE)) {
    fallback_message("run_mrnet")
    return(run_corr(x, weights = weights, ...))
  } else {
    p <- ncol(x)
    scores <- matrix(0, nrow = p, ncol = p)
    # Subset rows onto the samples in this group. (This method does not use
    # weights, so samples with a weight of at least 0.5 are used.)
    gene_names <- colnames(x)
    x <- as.matrix(x)[get_sample_index(weights, nrow(x)), , drop = FALSE]
    # Index the genes that have variability in their expression. This is 
    # done after subsetting the rows, since a gene can vary across all of the
    # samples and still be constant within one group.
    index <- variable_colsC(x)
    # If only 1 or fewer genes have variability, no network can be estimated.
    if(length(index) <= 1) 
      return(scores)
    x <- x[, index, drop = FALSE]
    
    mim <- minet::build.mim(x, estimator = estimator)
    scores[index, index] <- minet::mrnet(mim)
    
    colnames(scores) <- gene_names
    rownames(scores) <- NULL
    
    return(scores)
  }
}

#' Wrapper for shrinkage partial correlations
#' 
#' Conducts co-expression analysis using full partial correlations. A partial
#' correlation measures the association between two genes after accounting 
#' for all of the other genes in the pathway. These are computed from the 
#' shrinkage estimate of the correlation matrix \insertCite{schafer05}{dnapath},
#' which remains well-behaved when there are more genes than samples.
#' Can be used for the `network_inference` argument in \code{\link{dnapath}}.
#' 
#' The estimate is the same as the one given by `pcor.shrink()` in the 
#' `corpcor` package \insertCite{corpcor}{dnapath}, but it is computed by an 
#' implementation in this package that is faster for pathway-sized problems 
#' (see \code{\link{pcor_shrinkC}}). In the rare case that the estimated 
#' shrinkage intensity is zero and the sample correlation matrix is singular, 
#' a pseudoinverse is used (as is done in `corpcor`).
#' 
#' @param x A n by p matrix of gene expression data (n samples and p genes).
#' @param ranks If TRUE, the gene expression values will be converted to ranks
#' (across samples) prior to covariance estimation. If the weights are not all
#' 0 or 1, weighted ranks are used (see \code{\link{run_corr}}).
#' @param verbose If TRUE, the estimated shrinkage intensity is printed.
#' @param weights An optional vector of weights. This is used by `dnapath()` to
#' apply the probabilistic group labels to each observation when estimating the
#' group-specific network.
#' @param ... Additional arguments are ignored.
#' @return A p by p matrix of association scores.
#' @references 
#' \insertRef{schafer05}{dnapath}
#' 
#' \insertRef{corpcor}{dnapath}
#' @seealso 
#' \code{\link{run_aracne}}, 
#' \code{\link{run_bc3net}}, \code{\link{run_c3net}},
#' \code{\link{run_clr}}, \code{\link{run_corr}}, \code{\link{run_genie3}}, 
#' \code{\link{run_glasso}}, \code{\link{run_mrnet}}, and \code{\link{run_silencer}}
#' @export
#' @examples 
#' data(meso)
#' data(p53_pathways)
#' 
#' # To create a short example, we subset on two pathways from the p53 pathway list,
#' # and will only run 3 permutations for significance testing.
#' pathway_list <- p53_pathways[c(8, 13)]
#' n_perm <- 3
#' 
#' # Use this method to perform differential network analysis.
#' results <- dnapath(x = meso$gene_expression,
#'                    pathway_list = pathway_list,
#'                    group_labels = meso$groups,
#'                    n_perm = n_perm,
#'                    network_inference = run_pcor)
#' summary(results)
#' 
#' # The group-specific association matrices can be extracted using get_networks().
#' nw_list <- get_networks(results[[1]]) # Get networks for pathway 1.
#' 
#' \donttest{
#' # nw_list has length 2 and contains the inferred networks for the two groups.
#' # The gene names are the Entrezgene IDs from the original expression dataset.
#' # Renaming the genes in the dnapath results to rename those in the networks.
#' # NOTE: The temporary directory, tempdir(), is used in this example. In practice,
#' #       this argument can be removed or changed to an existing directory
#' results <- rename_genes(results, to = "symbol", species = "human",
#'                         dir_save = tempdir())
#' nw_list <- get_networks(results[[1]]) # The genes (columns) will have new names.
#' 
#' # (Optional) Plot the network (based on igraph plotting).
#' # First rename entrezgene IDs into gene symbols.
#' if(requireNamespace("igraph", quietly = TRUE)) plot_network(nw_list[[1]])
#' }
run_pcor <- function(x, weights = NULL, ranks = FALSE, verbose = FALSE, ...) {
  x <- as.matrix(x)
  p <- ncol(x)
  # Index the genes that have variability in their expression.
  index <- variable_colsC(x)
  # If only 1 or fewer genes have variability, no network can be estimated.
  if(length(index) <= 1) 
    return(matrix(0, nrow = p, ncol = p))
  
  # If the weights are all 0 or 1, use only the samples with a weight of 1. 
  # Otherwise, all samples are used along with their weights.
  index_rows <- get_sample_index(weights, nrow(x), soft = "keep")
  if(is.null(weights)) {
    weights <- rep(1, length(index_rows))
  } else {
    weights <- weights[index_rows]
  }
  
  # Compute the shrinkage estimate. The rows and columns to use are passed
  # along as indices so that no copies of `x` are needed; this matters because
  # the estimate is recomputed for every permutation.
  if(ranks) {
    # Weighted ranks are used, as in run_corr(method = "spearman"). If all of
    # the weights are equal (including known group labels, where only the
    # samples with a weight of 1 are kept), these are the usual ranks.
    x_ranks <- apply(x[index_rows, index, drop = FALSE], 2, weighted_rank,
                     weights = weights)
    scores <- pcor_shrinkC(x_ranks, weights, integer(0), integer(0))
  } else {
    if(!is.double(x)) {
      storage.mode(x) <- "double"
    }
    scores <- pcor_shrinkC(x, weights, index_rows, index)
  }
  
  # Note: this function is called twice for every permutation, so the steps 
  # below are written to avoid making extra copies of the matrix of scores.
  lambda <- attr(scores, "lambda")
  if(!attr(scores, "ok")) {
    # Degenerate cases, such as a singular correlation matrix with no 
    # shrinkage, which requires a pseudoinverse.
    if(ranks) {
      scores <- pcor_shrink_pinv(x_ranks, weights, lambda)
    } else {
      scores <- pcor_shrink_pinv(x[index_rows, index, drop = FALSE], weights, 
                                 lambda)
    }
  }
  attr(scores, "lambda") <- NULL
  attr(scores, "ok") <- NULL
  if(verbose) {
    cat("Estimated shrinkage intensity lambda (correlation matrix):",
        round(lambda, 4), "\n")
  }
  
  if(length(index) < p) {
    # Some genes were removed; fill in zeroes for them.
    scores <- embed_scores(scores, index, p)
  }
  
  if(!is.null(colnames(x))) {
    dimnames(scores) <- list(NULL, colnames(x))
  }
  
  return(scores)
}

#' Shrinkage partial correlations using a pseudoinverse
#' 
#' This is an internal function used by \code{\link{run_pcor}} for the cases
#' that \code{\link{pcor_shrinkC}} does not handle. The main one is when the
#' estimated shrinkage intensity is zero and there are more genes than samples: 
#' the correlation matrix is then singular, so it cannot be inverted, and the 
#' Moore-Penrose pseudoinverse is used in place of the inverse.
#' 
#' @param x A n by p matrix of gene expression data (n samples and p genes).
#' @param weights A vector of n non-negative weights. 
#' @param lambda The shrinkage intensity estimated by 
#' \code{\link{pcor_shrinkC}}.
#' @return A p by p matrix of partial correlations with zeroes on the diagonal.
#' @keywords internal
pcor_shrink_pinv <- function(x, weights, lambda) {
  if(nrow(x) < 3) {
    stop("Sample size too small! At least three samples are needed in each ",
         "group to estimate partial correlations.")
  }
  if(is.na(lambda)) {
    stop("The shrinkage intensity could not be estimated. Check that the ",
         "weights are non-negative and that at least two of them are nonzero.")
  }
  w <- weights / sum(weights)
  h1 <- 1 / (1 - sum(w^2))
  
  # Weighted sample correlation matrix.
  x <- sweep(x, 2, colSums(x * w), "-")
  sd_w <- sqrt(h1 * colSums(x^2 * w))
  x <- sweep(x, 2, ifelse(sd_w == 0, 1, sd_w), "/")
  mat <- (1 - lambda) * h1 * crossprod(x * sqrt(w))
  diag(mat) <- 1
  
  # Pseudoinverse: invert only the nonzero eigenvalues.
  eig <- eigen(mat, symmetric = TRUE)
  tol <- max(dim(x)) * max(abs(eig$values)) * .Machine$double.eps
  keep <- eig$values > tol
  vectors <- eig$vectors[, keep, drop = FALSE]
  mat_inv <- tcrossprod(sweep(vectors, 2, eig$values[keep], "/"), vectors)
  
  d <- sqrt(pmax(diag(mat_inv), 0))
  pcor <- -mat_inv / tcrossprod(d)
  pcor[!is.finite(pcor)] <- 0
  diag(pcor) <- 0
  
  return(pcor)
}

#' Fill in zeroes for the genes that were left out
#' 
#' This is an internal function used by the network inference wrappers. The
#' genes that have no variability are left out when a network is estimated; 
#' this puts the estimated scores back into a matrix that has a row and column
#' for every gene, with zeroes for the genes that were left out.
#' 
#' @param scores A square matrix of association scores for a subset of genes.
#' @param index The positions of those genes among all `p` genes.
#' @param p The total number of genes.
#' @return A p by p matrix of association scores.
#' @keywords internal
embed_scores <- function(scores, index, p) {
  full <- matrix(0, nrow = p, ncol = p)
  full[index, index] <- scores
  return(full)
}

#' Get the samples to use for a group
#' 
#' This is an internal function used by the network inference wrappers to 
#' turn the group weights into a set of rows.
#' 
#' @param weights A vector of weights, one for each sample, or NULL.
#' @param n The number of samples.
#' @param soft How weights that are not all 0 or 1 are handled. If 
#' "threshold", the samples with a weight of at least 0.5 are used. If "keep", 
#' all samples are used (for methods that can make use of the weights).
#' @return A vector of row indices. If `weights` is NULL, all rows are 
#' returned. If the weights are all 0 or 1, the rows with a weight of 1 are 
#' returned. 
#' @keywords internal
get_sample_index <- function(weights, n, soft = c("threshold", "keep")) {
  if(is.null(weights)) {
    return(seq_len(n))
  }
  if(all(weights == 1 | weights == 0)) {
    return(which(weights == 1))
  }
  if(match.arg(soft) == "keep") {
    return(seq_len(n))
  }
  return(which(weights >= 0.5))
}


#' Wrapper for silencer method
#' 
#' Conducts co-expression analysis using the matrix silencer method 
#' \insertCite{barzel13}{dnapath}. 
#' Can be used for the `network_inference` argument in \code{\link{dnapath}}.
#' 
#' @param x A n by p matrix of gene expression data (n samples and p genes).
#' @param weights An optional vector of weights. This is used by `dnapath()` to
#' apply the probabilistic group labels to each observation when estimating the
#' group-specific network.
#' @param method Argument is passed into \code{\link[stats]{cor}}.
#' @param verbose If TRUE, updates are printed during the estimation process.
#' @param ... Additional arguments are ignored.
#' @return A p by p matrix of association scores.
#' @references 
#' \insertRef{barzel13}{dnapath}
#' @seealso 
#' \code{\link{run_aracne}}, 
#' \code{\link{run_bc3net}}, \code{\link{run_c3net}},
#' \code{\link{run_clr}}, \code{\link{run_corr}}, \code{\link{run_genie3}}, 
#' \code{\link{run_glasso}}, \code{\link{run_mrnet}}, and
#' \code{\link{run_pcor}}
#' @export
#' @examples
#' data(meso)
#' data(p53_pathways)
#' 
#' # To create a short example, we subset on two pathways from the p53 pathway list,
#' # and will only run 1 permutation for significance testing.
#' pathway_list <- p53_pathways[13]
#' n_perm <- 1
#' 
#' # Use this method to perform differential network analysis.
#' # The parameters in run_silencer() can be adjusted using the ... argument.
#' # For example, the 'method' parameter can be specified as shown here.
#' results <- dnapath(x = meso$gene_expression,
#'                    pathway_list = pathway_list,
#'                    group_labels = meso$groups,
#'                    n_perm = n_perm,
#'                    network_inference = run_silencer,
#'                    method = "spearman")
#' summary(results)
#' 
#' # The group-specific association matrices can be extracted using get_networks().
#' nw_list <- get_networks(results) # Get networks for the pathway
#' 
#' \donttest{
#' # nw_list has length 2 and contains the inferred networks for the two groups.
#' # The gene names are the Entrezgene IDs from the original expression dataset.
#' # Renaming the genes in the dnapath results to rename those in the networks.
#' # NOTE: The temporary directory, tempdir(), is used in this example. In practice,
#' #       this argument can be removed or changed to an existing directory
#' results <- rename_genes(results, to = "symbol", species = "human",
#'                         dir_save = tempdir())
#' nw_list <- get_networks(results) # The genes (columns) will have new names.
#' 
#' # (Optional) Plot the network (based on igraph plotting).
#' # First rename entrezgene IDs into gene symbols.
#' if(requireNamespace("igraph", quietly = TRUE)) plot_network(nw_list[[1]])
#' }
run_silencer <- function(x, weights = NULL, method = "spearman", 
                         verbose = FALSE, ...) {
  p <- ncol(x)
  scores <- matrix(0, nrow = p, ncol = p)
  # Subset rows onto the samples in this group. (This method does not use
  # weights, so samples with a weight of at least 0.5 are used.)
  gene_names <- colnames(x)
  x <- as.matrix(x)[get_sample_index(weights, nrow(x)), , drop = FALSE]
  # Index the genes that have variability in their expression. This is 
  # done after subsetting the rows, since a gene can vary across all of the
  # samples and still be constant within one group.
  index <- variable_colsC(x)
  # If only 1 or fewer genes have variability, no network can be estimated.
  if(length(index) <= 1) 
    return(scores)
  x <- x[, index, drop = FALSE]
  
  Norm <-  0.5
  # First calculate correlation matrix.
  G <- cor(x, method = method)
  G[is.na(G) | is.nan(G)] <- 0
  # diag(G) <- 0
  
  # Preprocessing: check singularity of G.
  N <- nrow(G)
  R <- qr(G)$rank
  
  alpha <- 1
  
  if(R < N) {
    G <- G * 0.5 # Initial Norm = 0.5.
    diag(G) <- 1
    alpha <- alpha * Norm
  }
  
  MaxValue <- 2
  Maximum <- 0.9
  Minimum <- 0.5
  
  Go <- G - diag(N)
  S <- Go
  
  n <- 0
  while((MaxValue <= Minimum || MaxValue >= Maximum) && n < 20) {
    Go <- G - diag(N)
    
    # Perform the transformation.
    # Note: G is symmetric, so the diagonal of `Go %*% G` is `rowSums(Go * G)`.
    S <- (Go + diag(rowSums(Go * G), nrow = N)) %*% solve(G)
    MaxValue <- max(abs(eigen(S, only.values = TRUE)$values))
    
    if(MaxValue <= Minimum || MaxValue >= Maximum) {
      Norm <- 1 / (sqrt(MaxValue / 0.5 * (Maximum - Minimum)))
      # If Norm is close to 1, calculate again.
      if(abs(1 - Norm) < 0.01) {
        Norm <- 1 / (sqrt(MaxValue / 0.5 * (Maximum + Minimum)))
      }
      G <- G * Norm
      diag(G) <- 1
      alpha <- alpha * Norm
    }
    
    n <- n + 1
    
    if(verbose) {
      cat(paste("n =", n, 
                "- alpha =", round(alpha, 4), 
                "MaxValue =", round(MaxValue, 4),
                "Norm =", round(Norm, 4), "\n"))
    }
  }
  
  # S <- cov2cor(S)
  diag(S) <- 0
  S <- S / max(abs(S))
  S <- 0.5 * (S + t(S))
  
  scores[index, index] <- S
  colnames(scores) <- gene_names
  
  return(scores)
}


#' Wrapper for partial correlations with Empirical Bayes FDR correction
#' 
#' Conducts co-expression analysis using full partial correlations (see 
#' \code{\link{run_pcor}}), and then keeps only the partial correlations that 
#' stand out from the rest; all others are set to zero. 
#' Can be used for the `network_inference` argument in \code{\link{dnapath}}.
#' 
#' The idea is that most pairs of genes in a pathway are not directly 
#' associated, so the bulk of the estimated partial correlations shows what 
#' the estimates look like when there is no association (the null 
#' distribution). A partial correlation is kept if values like it are 
#' noticeably more common in the data than the null distribution can explain.
#' 
#' Formally, this is an empirical Bayes local false discovery rate approach 
#' \insertCite{efron04}{dnapath}. Let \eqn{f} denote the density of all of the 
#' estimated partial correlations in the pathway, and \eqn{f_0} the density 
#' of those with no association. The partial correlation \eqn{v} is kept if 
#' \deqn{f(v) / f_0(v) > \textrm{thrsh},}{f(v) / f0(v) > thrsh,}
#' which is equivalent to the estimated local false discovery rate, 
#' \eqn{f_0(v) / f(v)}, being below \eqn{1 / \textrm{thrsh}}{1 / thrsh}.
#' The following estimates and approximations are used:
#' \itemize{
#'   \item \eqn{f_0} is taken to be a normal density with its mean set to the 
#'   median of the partial correlations and its standard deviation set to 
#'   1.4826 times their median absolute deviation. These are robust estimates 
#'   that assume most pairs of genes have no association.
#'   \item \eqn{f} is estimated by a kernel density estimate 
#'   (\code{\link[stats]{density}} with its default settings).
#'   \item The proportion of pairs with no association is taken to be 1 in the 
#'   local false discovery rate, which makes the rule conservative.
#'   \item If more than half of the partial correlations are equal (so that 
#'   the median absolute deviation is zero), the null distribution is a single
#'   value, and every partial correlation that differs from it is kept.
#' }
#' 
#' @param x A n by p matrix of gene expression data (n samples and p genes).
#' @param weights An optional vector of weights. This is used by `dnapath()` to
#' apply the probabilistic group labels to each observation when estimating the
#' group-specific network.
#' @param ranks If TRUE, the gene expression values will be converted to ranks
#' (across samples) prior to covariance estimation.
#' @param thrsh A positive value (defaults to 1.5). A partial correlation is 
#' kept if the density of all partial correlations at that value is more than 
#' `thrsh` times the density under the null distribution. Larger values keep 
#' fewer edges.
#' @param verbose Argument is passed into \code{\link{run_pcor}}.
#' @param ... Additional arguments are ignored.
#' @return A p by p matrix of association scores.
#' @references 
#' \insertRef{efron04}{dnapath}
#' 
#' \insertRef{schafer05}{dnapath}
#' 
#' \insertRef{corpcor}{dnapath}
#' @seealso 
#' \code{\link{run_aracne}}, 
#' \code{\link{run_bc3net}}, \code{\link{run_c3net}},
#' \code{\link{run_clr}}, \code{\link{run_corr}}, \code{\link{run_genie3}}, 
#' \code{\link{run_glasso}}, \code{\link{run_mrnet}}, and \code{\link{run_silencer}}
#' @export
#' @examples 
#' data(meso)
#' data(p53_pathways)
#' 
#' # To create a short example, we subset on two pathways from the p53 pathway list,
#' # and will only run 3 permutations for significance testing.
#' pathway_list <- p53_pathways[c(8, 13)]
#' n_perm <- 3
#' 
#' # Use this method to perform differential network analysis.
#' results <- dnapath(x = meso$gene_expression,
#'                    pathway_list = pathway_list,
#'                    group_labels = meso$groups,
#'                    n_perm = n_perm,
#'                    network_inference = run_pcor_fdr)
#' summary(results)
#' 
#' # The group-specific association matrices can be extracted using get_networks().
#' nw_list <- get_networks(results[[1]]) # Get networks for pathway 1.
#' 
#' \donttest{
#' # nw_list has length 2 and contains the inferred networks for the two groups.
#' # The gene names are the Entrezgene IDs from the original expression dataset.
#' # Renaming the genes in the dnapath results to rename those in the networks.
#' # NOTE: The temporary directory, tempdir(), is used in this example. In practice,
#' #       this argument can be removed or changed to an existing directory
#' results <- rename_genes(results, to = "symbol", species = "human",
#'                         dir_save = tempdir())
#' nw_list <- get_networks(results[[1]]) # The genes (columns) will have new names.
#' 
#' # (Optional) Plot the network (based on igraph plotting).
#' # First rename entrezgene IDs into gene symbols.
#' if(requireNamespace("igraph", quietly = TRUE)) plot_network(nw_list[[1]])
#' }
run_pcor_fdr <- function(x, weights = NULL, ranks = TRUE, thrsh = 1.5, 
                         verbose = FALSE, ...) {
  p <- ncol(x)
  
  # First, estimate the network using the partial correlation method.
  scores <- run_pcor(x, weights = weights, ranks = ranks, verbose = verbose, ...)
  
  # Extract the individual partial correlation estimates.
  vals <- scores[lower.tri(scores)]
  # Estimate the mean and standard deviation of the null distribution.
  mu.f0 <- median(vals) # Use median since distribution of scores may be skewed.
  sigma.f0 <- 1.4826 * median(abs(vals - median(vals))) # Use 1.4826 * MAD.
  
  if(!(sigma.f0 > 0)) {
    # More than half of the estimates are equal (for example, all zero), so 
    # the null distribution is a single value. Keep any estimate that differs.
    is_significant <- (vals != mu.f0)
  } else {
    # Empirical Bayes local FDR. The density of the estimates under the null 
    # distribution is f0, and the density of all of the estimates is f.
    f0 <- dnorm(vals, mu.f0, sigma.f0)
    f <- approx(density(vals), xout = vals)$y
    
    # # Note: The estimated null distribution and empirical distribution can
    # # be plotted using these lines of code:
    # ordered_vals <- order(vals)
    # plot(vals[ordered_vals], f0[ordered_vals], col = "blue", type = "l",
    #      main = "Empirical Bayes fdr")
    # lines(vals[ordered_vals], f[ordered_vals], col = "orange")
    # lines(vals[ordered_vals], f[ordered_vals] / f0[ordered_vals], col = "red")
    
    # An estimate is significant if values like it are more common than the 
    # null distribution can explain: f / f0 > thrsh. (This is the same as the 
    # local false discovery rate, f0 / f, being below 1 / thrsh. If f0 is 
    # zero, then the estimate is far outside of the null distribution.)
    is_significant <- (f > thrsh * f0)
    is_significant[is.na(is_significant)] <- FALSE
  }
  
  # Find significant edges.
  sig_scores <- matrix(0, nrow = p, ncol = p)
  sig_scores[lower.tri(sig_scores)] <- vals * is_significant
  sig_scores <- sig_scores + t(sig_scores)
  colnames(sig_scores) <- colnames(scores)
  
  return(sig_scores)
}

# An environment used to keep track of which messages have been shown.
.dnapath_messages <- new.env(parent = emptyenv())

#' Show a message once per session
#' 
#' The network inference wrappers are called many times during a single 
#' analysis (twice for every permutation of every pathway). This function is 
#' used so that a message about a missing package is shown the first time 
#' only, rather than on every call.
#' 
#' @param key A string identifying the message.
#' @param ... The message; passed into \code{\link{message}}.
#' @return TRUE (invisibly) if the message was shown, and FALSE otherwise.
#' @keywords internal
message_once <- function(key, ...) {
  if(exists(key, envir = .dnapath_messages, inherits = FALSE)) {
    return(invisible(FALSE))
  }
  assign(key, TRUE, envir = .dnapath_messages)
  message(..., " (This message is shown once per session.)")
  invisible(TRUE)
}

# The package needed by each network inference wrapper that falls back on
# run_corr() when that package is not installed.
inference_packages <- c(run_aracne = "minet", run_bc3net = "bc3net",
                        run_c3net = "bc3net", run_clr = "minet",
                        run_genie3 = "GENIE3", run_glasso = "huge",
                        run_mrnet = "minet")

#' Report that a network inference method is falling back on run_corr()
#'
#' @param method The name of the wrapper, such as "run_aracne". It must be
#' one of the names in `inference_packages`.
#' @return TRUE (invisibly) if the message was shown, and FALSE otherwise.
#' @keywords internal
fallback_message <- function(method) {
  replacement <- if(method == "run_glasso") {
    "run_corr(x, method = 'pearson')"
  } else {
    "run_corr()"
  }
  message_once(method, "Warning: The `", inference_packages[[method]],
               "` package must be installed to use ", method, "(). Using ",
               replacement, " instead.")
}

#' Report a missing package before the analysis starts
#'
#' This is an internal function used by \code{\link{dnapath}}. If
#' `network_inference` is one of the wrappers that falls back on
#' \code{\link{run_corr}} when a package is missing, the message is shown
#' here, once, in the main R process. Otherwise the message would be shown by
#' each forked process when `mc.cores > 1`, since each one keeps its own
#' record of which messages have been shown.
#'
#' @param network_inference The network inference function.
#' @return TRUE (invisibly) if a message was shown, and FALSE otherwise.
#' @keywords internal
check_inference_packages <- function(network_inference) {
  for(method in names(inference_packages)) {
    if(identical(network_inference, get(method, mode = "function"))) {
      if(!requireNamespace(inference_packages[[method]], quietly = TRUE)) {
        return(fallback_message(method))
      }
      break
    }
  }
  invisible(FALSE)
}
