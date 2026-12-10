#' Rename genes in the differential network analysis
#' 
#' Converts the gene identifiers in the results, for example from Entrez gene
#' IDs to gene symbols. A good practice is to use stable identifiers, such as
#' Entrez gene IDs, throughout the analysis and to rename the genes only when
#' looking at the results: symbols are easier to read, but some are ambiguous
#' and they change over time.
#' 
#' @param x A 'dnapath_list' or 'dnapath' object from \code{\link{dnapath}},
#' a pathway list, or a vector of gene names. 
#' @param gene_mat (Optional) A matrix or data frame with two columns: the 
#' first contains the current gene names, and the second the new names. Any 
#' genes that are not in `gene_mat` keep their current names. 
#' @param to (Optional) The type of identifier to rename the genes to: 
#' "symbol", "entrez", or "ensembl". The mapping is obtained with
#' \code{\link{map_gene_ids}}, which uses the `org.Hs.eg.db` package (human
#' genes only). Either `gene_mat` or `to` must be provided.
#' @param from The type of identifier currently used for the genes, when `to`
#' is used. Defaults to "entrez".
#' @return Returns `x` with all gene names updated.
#' @seealso 
#' \code{\link{map_gene_ids}}, \code{\link{get_genes}}
#' @export
#' @examples 
#' data(psoriasis)
#' data(psoriasis_pathways)
#' results <- dnapath(psoriasis$expression, psoriasis_pathways[1:3],
#'                    group_labels = psoriasis$groups, n_perm = 10, seed = 0)
#' summary(results[[1]]) # The genes are Entrez gene IDs.
#' 
#' # The psoriasis data include a table of gene symbols, which can be used to
#' # rename the genes.
#' results_symbols <- rename_genes(results, gene_mat = psoriasis$genes)
#' summary(results_symbols[[1]])
#' 
#' # In general, the symbols can be looked up using the org.Hs.eg.db package.
#' if(requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
#'   results_symbols <- rename_genes(results, to = "symbol")
#' }
rename_genes <- function(x, gene_mat = NULL, to = NULL, from = "entrez") {
  if(!is.null(to)) {
    if(!is.null(gene_mat)) {
      stop("Only one of `gene_mat` and `to` should be provided.")
    }
    gene_mat <- map_gene_ids(get_genes(x), from = from, to = to)
    is_unmapped <- is.na(gene_mat$to)
    if(any(is_unmapped)) {
      message("No ", to, " was found for ", sum(is_unmapped), " of the ", 
              nrow(gene_mat), " genes; these keep their current names.")
    }
    gene_mat <- gene_mat[!is_unmapped, , drop = FALSE]
  } else if(is.null(gene_mat)) {
    stop("Either `gene_mat` or `to` must be provided.")
  }
  
  if(is.vector(gene_mat) && length(gene_mat) == 2) {
    gene_mat <- matrix(gene_mat, ncol = 2)
  } else if(ncol(gene_mat) != 2) {
    stop(deparse(substitute(gene_mat)), " is not a 2 column matrix or vector ", 
         "of length 2.")
  }
  
  # Extract the current and new names from gene_mat. If either column is a 
  # factor, coerce it into character.
  get_column <- function(k) {
    if(is.data.frame(gene_mat)) {
      vals <- gene_mat[[k]]
    } else {
      vals <- gene_mat[, k]
    }
    if(is.factor(vals)) {
      vals <- as.character(vals)
    }
    return(vals)
  }
  old_names <- get_column(1)
  new_names <- get_column(2)
  
  # Maps a vector of gene names onto their new names. All of the genes are 
  # looked up in a single pass using match(). 
  update_names <- function(genes) {
    index <- match(genes, old_names)
    # Warn if any of these genes have more than one new name in the mapping; 
    # the first one is used.
    is_duplicated <- old_names[index[!is.na(index)]] %in% 
      old_names[duplicated(old_names)]
    if(any(is_duplicated)) {
      warning("Duplicate names found for ", 
              paste(unique(genes[!is.na(index)][is_duplicated]), collapse = ", "), 
              ". Using the first match for each.")
    }
    # If no new name is found, keep the original.
    renamed <- genes
    renamed[!is.na(index)] <- new_names[index[!is.na(index)]]
    # Warn if genes that had different names now share a name (for example, 
    # if two genes are mapped to the same symbol).
    is_shared <- duplicated(renamed) & !duplicated(genes)
    if(any(is_shared)) {
      warning("After renaming, more than one gene is named: ", 
              paste(unique(renamed[is_shared]), collapse = ", "), 
              ". Results for these genes will be hard to tell apart.")
    }
    return(unname(renamed))
  }
  
  if(inherits(x, "dnapath") || inherits(x, "dnapath_list")) {
    new_gene_names <- update_names(x$param$gene_names)
    x$param$gene_names <- new_gene_names
    colnames(x$param$x) <- new_gene_names
    
  } else if(is.list(x) &&
            (all(sapply(x, is.character)) || all(sapply(x, is.numeric)))) {
    # If x appears to be a pathway_list, then update its gene names.
    x <- lapply(x, update_names)
  } else if(is.character(x) || is.numeric(x)) {
    # If x appears to be a single pathway (a vector of strings), update its names.
    x <- update_names(x)
  } else {
    stop(deparse(substitute(x)), " must be a 'dnapath_list' or 'dnapath'", 
         " object, a pathway list, or a vector of gene names.")
  }
  
  return(x)
}


#' Get the gene names from a differential network analysis
#' 
#' @param x A 'dnapath_list' or 'dnapath' object from \code{\link{dnapath}},
#' or a pathway list. 
#' @return Returns a vector containing all the genes in `x`.
#' @seealso 
#' \code{\link{rename_genes}}, \code{\link{map_gene_ids}}
#' @export
#' @examples 
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' genes <- get_genes(results)
get_genes <- function(x) {
  if(inherits(x, "dnapath_list")) {
    genes <- x$param$gene_names
  } else if(inherits(x, "dnapath")) {
    index <- x$pathway$genes
    genes <- x$param$gene_names[index]
  } else if(is.list(x) &&
            (all(sapply(x, is.character)) || all(sapply(x, is.numeric)))) {
    # If x looks like a pathway list.
    genes <- unique(unlist(x))
  } else if(is.character(x) || is.numeric(x)) {
    # If x looks like a single pathway.
    genes <- x
  } else {
    stop(deparse(substitute(x)), " must be a 'dnapath_list' or 'dnapath'", 
         " object, a pathway list, or a vector of gene names.")
  }
  
  # Remove any names (which may be present when x is pathway).
  genes <- unname(genes)
  
  return(genes)
}


#' Remove pathways with non-significant DC scores.
#' 
#' @param x A 'dnapath_list' object from \code{\link{dnapath}}.
#' @param alpha_pathway Threshold for pathway p-values to determine significance.
#' If NULL, defaults to 0.05 or the minimum possible threshold (based on the
#' number of permutations that were run).
#' @param monotonized If TRUE, monotonized p-values are used.
#' @return A 'dnapath_list' object containing only those pathways with differential
#' connectivity p-values below `alpha`, sorted by their DC score. If no 
#' pathways meet the threshold, a 'dnapath_list' with no pathways is returned 
#' (its `length()` is 0).
#' @export
#' @examples 
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' results_sig <- filter_pathways(results)
filter_pathways <- function(x, alpha_pathway = NULL, monotonized = FALSE) {
  if(!inherits(x, "dnapath_list"))
    stop(deparse(substitute(x)), " is not a 'dnapath_list' object.")
  
  if(is.null(alpha_pathway)) {
    alpha_pathway <- max(0.05, get_min_alpha(x))
  }
  if(alpha_pathway < get_min_alpha(x)) {
    warning("alpha_pathway = ", alpha_pathway, " is too low given the number of ",
            "permutations. Setting to ", get_min_alpha(x))
    alpha_pathway <- get_min_alpha(x)
  }
  
  if(monotonized) {
    index <- which(vapply(x$pathway, function(path) {
      isTRUE(path$p_value_path_mono <= alpha_pathway)
    }, logical(1)))
  } else {
    index <- which(vapply(x$pathway, function(path) {
      isTRUE(path$p_value_path <= alpha_pathway)
    }, logical(1)))
  }
  
  # Note: if no pathways meet the threshold, the result contains no pathways.
  x <- x[index]
  x <- sort(x)
  return(x)
}


#' Summarize differential connectivity of genes in a pathway
#' 
#' @param x A 'dnapath' object of a single pathway.
#' @param alpha Threshold for p-values of gene DC scores, used to
#' subset the x. If NULL (or 1), x for all genes are shown.
#' @param monotonized If TRUE, monotonized p-values are used.
#' @return A tibble summarizing the differential connectivity of genes in
#' the pathway.
#' @keywords internal
summarize_genes_for_pathway <- function(x, alpha = NULL, monotonized = FALSE) {
  if(!inherits(x, "dnapath"))
    stop(deparse(substitute(x)), " is not a 'dnapath' object.")
  
  if(is.null(alpha)) {
    alpha <- 1
  }
  if(alpha < get_min_alpha(x)) {
    warning("alpha = ", alpha, " is too low given the number of ",
            "permutations. Setting to ", get_min_alpha(x))
    alpha <- get_min_alpha(x)
  }
  
  genes <- get_genes(x)
  
  if(is.null(x$pathway$name)) x$pathway$name <- "unnamed"
  
  
  if(monotonized) {
    p_values <- x$pathway$p_value_genes_mono
  } else {
    p_values <- x$pathway$p_value_genes
  }
  
  if(any(is.na(p_values))) {
    # p_values will be NA if the inferred network is empty.
    index <- NULL
  } else {
    index <- which(p_values <= alpha)
  }
  
  if(length(index) == 0) {
    # If no genes meet the threshold, return an empty tibble.
    return(tibble::tibble(pathway = character(),
                          genes = character(),
                          dc_score = numeric(),
                          p_value = numeric(),
                          mean_expr1 = numeric(),
                          mean_expr2 = numeric()))
  }
  
  mean_expr <- get_mean_expr_mat(x)
  
  df <- tibble::tibble(pathway = x$pathway$name,
                       genes = genes[index],
                       dc_score = x$pathway$d_genes[index],
                       p_value = p_values[index],
                       mean_expr1 = mean_expr[1, index],
                       mean_expr2 = mean_expr[2, index])
  
  df <- df[order(df$p_value, -pmax(df$mean_expr1, df$mean_expr2)), ]
  
  return(df)
}



#' Summarize the differential connectivity of pathways.
#' 
#' @param x A 'dnapath_list' object from \code{\link{dnapath}}.
#' @param alpha Threshold for p-values of pathway DC scores. 
#' Defaults to 1, which leads to results for all pathways being shown.
#' @param alpha_gene Threshold for p-values of gene DC scores. Used to determine
#' the number of genes that are differentially connected within each pathway.
#' Defaults to 0.1 or the minimum possible threshold for the number
#' of permutations performed, whichever is greater.
#' @param monotonized If TRUE, monotonized p-values are used.
#' @return A tibble with one row for each pathway and the columns: `pathway`,
#' the pathway name; `dc_score`, the differential connectivity score of the 
#' pathway; `p_value`, its p-value; `n_genes`, the number of the pathway's 
#' genes that are in the expression data (these are the genes that were 
#' analyzed); `n_dc`, the number of those genes that are differentially 
#' connected (p-value at most `alpha_gene`); `mean_expr1` and `mean_expr2`, 
#' the average expression of the analyzed genes in each group; and 
#' `pathway_size`, the number of genes in the pathway, including any that 
#' are not in the expression data.
#' @seealso 
#' \code{\link{summarize_genes}}, \code{\link{summarize_edges}}
#' @export
#' @examples 
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' summarize_pathways(results)
summarize_pathways <- function(x, alpha = 1, alpha_gene = 0.1,
                               monotonized = FALSE) {
  if(inherits(x, "dnapath")) {
    # If a single pathway is provided, return a summary of the edges.
    return(summarize_edges(x))
  } else if(!inherits(x, "dnapath_list")) {
    stop(deparse(substitute(x)), " is not a 'dnapath_list' or ",
         "'dnapath' object.")
  }
  
  if(is.null(alpha)) {
    alpha <- 1
  }
  if(alpha < get_min_alpha(x)) {
    warning("alpha = ", alpha, " is too low given the number of ",
            "permutations. Setting to ", get_min_alpha(x))
    alpha <- get_min_alpha(x)
  }
  
  if(monotonized) {
    p_value <- sapply(x$pathway, function(path) path$p_value_path_mono)
  } else {
    p_value <- sapply(x$pathway, function(path) path$p_value_path)
  }
  
  if(length(x) == 0) {
    index <- NULL
  } else if(alpha == 1) {
    # Include pathways with NA p-values, which can result from empty networks.
    index <- 1:length(p_value)
  } else {
    index <- which(p_value <= alpha)
  }
  
  if(length(index) == 0) 
    # If no genes meet the threshold, return an empty tibble.
    return(tibble::tibble(pathway = character(),
                          dc_score = double(),
                          p_value = double(),
                          n_genes = integer(),
                          n_dc = integer(),
                          mean_expr1 = double(),
                          mean_expr2 = double(),
                          pathway_size = integer()))
  
  # Remove any pathways that have high DC p-value.
  x <- x[index]
  pathway <- names(x)
  d_pathway <- sapply(x$pathway, function(x) x$d_pathway)
  p_value <- p_value[index]
  # The number of genes analyzed, and the size of the pathway (which can be 
  # larger, if some of its genes are not in the expression data).
  n_genes <- unname(vapply(x$pathway, function(x) length(x$genes), integer(1)))
  pathway_size <- unname(vapply(x$pathway, function(x) as.integer(x$n_genes), 
                                integer(1)))
  
  if(is.null(alpha_gene)) {
    alpha_gene <- 0.1
  }
  if(alpha_gene < get_min_alpha(x)) {
    warning("alpha_gene = ", alpha_gene, " is too low given the number of ",
            "permutations. Setting to ", get_min_alpha(x))
    alpha_gene <- get_min_alpha(x)
  }
  
  if(monotonized) {
    n_genes_dc <- sapply(x$pathway, function(x) 
      sum(x$p_value_genes_mono <= alpha_gene, na.rm = TRUE))
  } else {
    n_genes_dc <- sapply(x$pathway, function(x) 
      sum(x$p_value_genes <= alpha_gene, na.rm = TRUE))
  }
  
  mean_expr1 <- rep(0, length(x))
  mean_expr2 <- rep(0, length(x))
  mean_expr <- get_mean_expr_mat(x)
  for(i in 1:length(x)) {
    index_genes <- x$pathway[[i]]$genes
    mean_expr1[i] <- mean(mean_expr[1, index_genes])
    mean_expr2[i] <- mean(mean_expr[2, index_genes])
  }
  
  # Note, the mean expression of a pathway is averaged over the pathway's genes
  # that are present in the expression data; genes in the pathway that are 
  # missing from the expression data do not contribute.
  
  df <- tibble::tibble(pathway = pathway,
                       dc_score = d_pathway,
                       p_value = p_value,
                       n_genes = n_genes,
                       n_dc = n_genes_dc,
                       mean_expr1 = mean_expr1,
                       mean_expr2 = mean_expr2,
                       pathway_size = pathway_size)
  
  alpha_gene <- round(alpha_gene, 3)
  colnames(df)[5] <- paste0("n_dc (", ifelse(alpha_gene == 0, 
                                             "<0.001", alpha_gene), ")")
  
  return(df)
}


#' Summarize the differential connectivity of genes over all pathways.
#' 
#' @param x A 'dnapath_list' object from \code{\link{dnapath}}.
#' @param alpha Threshold for p-values of gene DC scores. Used to determine
#' the number of pathways that each gene is differentially connected in.
#' Defaults to 0.1 or the minimum possible threshold for the number
#' of permutations performed, whichever is greater.
#' @param monotonized If TRUE, monotonized p-values are used.
#' @return A tibble summarizing the differential connectivity of genes across
#' all pathways.
#' @seealso 
#' \code{\link{summarize_pathways}}, \code{\link{summarize_edges}}
#' @export
#' @examples 
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' summarize_genes(results) # Summary of genes across all pathways.
#' summarize_genes(results[[1]]) # Summary of genes within the first pathway.
summarize_genes <- function(x, alpha = 0.1, monotonized = FALSE) {
  if(inherits(x, "dnapath")) {
    return(summarize_genes_for_pathway(x, alpha, monotonized))
  } else if(!inherits(x, "dnapath_list")) {
    stop(deparse(substitute(x)), " is not a 'dnapath_list' or ",
         "'dnapath' object.")
  }
  
  if(is.null(alpha)) {
    alpha <- max(0.1, get_min_alpha(x))
  }
  if(alpha < get_min_alpha(x)) {
    warning("alpha = ", alpha, " is too low given the number of ",
            "permutations. Setting to ", get_min_alpha(x))
    alpha <- get_min_alpha(x)
  }
  
  # If there are no pathway results, return an empty table.
  if(length(x) == 0) {
    return(tibble::tibble(gene = character(0),
                          n_pathways = integer(0),
                          n_dc = double(0),
                          mean_expr1 = double(0),
                          mean_expr2 = double(0)))
  }
  
  gene_list <- x$param$gene_names
  n_pathways <- x$param$n_pathways_containing_gene
  p <- length(gene_list)
  mean_expr <- get_mean_expr_mat(x)
  
  n_dc <- integer(p)
  
  for(i in 1:length(x)) {
    index <- x$pathway[[i]]$genes
    # First check that p_values are not NA, which happens if inferred network is empty.
    if(!any(is.na(x$pathway[[i]]$p_value_genes))) {
      if(monotonized) {
        n_dc[index] <- n_dc[index] + (x$pathway[[i]]$p_value_genes_mono <= alpha)
      } else {
        n_dc[index] <- n_dc[index] + (x$pathway[[i]]$p_value_genes <= alpha)
      }
    }
  }
  
  # Create summary table.
  # Subset on genes that were significantly DC in at least 1 pathway.
  index <- n_pathways > 0
  df <- tibble::tibble(gene = gene_list[index],
                       n_pathways = n_pathways[index],
                       n_dc = n_dc[index],
                       mean_expr1 = mean_expr[1, index],
                       mean_expr2 = mean_expr[2, index])
  
  df <- df[order(-df$n_dc, -pmax(df$mean_expr1, df$mean_expr2)), ]
  
  # Note, pathways containing a gene can be found by using:
  #  > subset(x, genes = gene_name)
  
  alpha <- round(alpha, 3)
  colnames(df)[3] <- paste0("n_dc (", 
                            ifelse(alpha == 0, "<0.001", alpha), 
                            ")")
  
  return(df)
}

#' Summarize differential connections for a pathway
#' 
#' @param x A 'dnapath' object from \code{\link{dnapath}}.
#' @param alpha Threshold for p-values of edge DC scores.
#' Defaults to 0.1 or the minimum possible threshold for the number
#' of permutations performed, whichever is greater.
#' @param monotonized If TRUE, monotonized p-values are used.
#' @param require_dc_genes If TRUE, the gene-level differential connectivity
#' p-value of the two genes for a given edge are also considered when deciding
#' whether an edge is differentially connected. If neither gene is significantly
#' differentially connected, then the edge between them will not be either.
#' @return A tibble summarizing the differential connections in
#' the pathway.
#' @seealso 
#' \code{\link{summarize_pathways}}, \code{\link{summarize_genes}}
#' @export
#' @examples 
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' summarize_edges(results[[1]])
summarize_edges <- function(x, alpha = 0.1, monotonized = FALSE, 
                            require_dc_genes = FALSE) {
  if(inherits(x, "dnapath_list"))
    stop("Summary of edges is not available for `dnapath_list` object. ",
         "Try again using a specific pathway, which can be done by ",
         "indexing the 'dnapath_list' object; for example ",
         deparse(substitute(x)), "[[1]] will access the first pathway.")
  if(!inherits(x, "dnapath"))
    stop(deparse(substitute(x)), " is not a 'dnapath' object.")
  check_edges_stored(x)
  
  if(is.null(alpha)) {
    alpha <- 0.1
  }
  if(alpha < get_min_alpha(x)) {
    warning("alpha = ", alpha, " is too low given the number of ",
            "permutations. Setting to ", get_min_alpha(x))
    alpha <- get_min_alpha(x)
  }
  
  # Note, d_edges, p_value_edges, nw1, nw2, etc. are lower tri of matrix,
  # and these fill the matrix by column.
  genes <- x$param$gene_names[x$pathway$genes]
  # The two genes (as positions in the pathway) that each edge connects.
  edge_genes <- edge_gene_index(length(genes))
  
  # Subset on x with p-values below alpha
  if(monotonized) {
    p_values <- x$pathway$p_value_edges_mono
    p_values_genes <- x$pathway$p_value_genes_mono
  } else {
    p_values <- x$pathway$p_value_edges
    p_values_genes <- x$pathway$p_value_genes
  }
  
  if(require_dc_genes) {
    # Calculate the min of the p-values for the gene-level differential
    # connectivity of the two genes corresponding to each edge.
    p_values_gene_min <- pmin(p_values_genes[edge_genes[, 1]], 
                              p_values_genes[edge_genes[, 2]])
  }
  
  if(any(is.na(p_values))) {
    index <- NULL
  } else {
    # Determine which edges are significantly differentially connected.
    is_dc_edge <- ((p_values <= alpha))
    if(require_dc_genes) {
      is_dc_edge <- is_dc_edge & (p_values_gene_min <= alpha)
    }
    index <- which(is_dc_edge)
  }
  
  
  
  if(length(index) == 0)
    # If no edges meet the threshold, return an empty tibble.
    return(tibble::tibble(pathway = character(),
                          edges = character(),
                          dc_score = numeric(),
                          p_value = numeric(),
                          nw1 = numeric(),
                          nw2 = numeric()))
  
  pathway <- names(x)
  if(is.null(pathway)) pathway <- "unnamed"
  
  # Create the labels for the differentially connected edges.
  edges <- paste(genes[edge_genes[index, 2]], genes[edge_genes[index, 1]], 
                 sep = " - ")
  
  df <- tibble::tibble(pathway = pathway,
                       edges = edges,
                       dc_score = x$pathway$d_edges[index],
                       p_value = p_values[index],
                       nw1 = x$pathway$nw1[index],
                       nw2 = x$pathway$nw2[index])
  
  return(df)
}


#' Get the genes connected by each edge
#' 
#' The edge-level results for a pathway are stored as vectors that follow the 
#' lower triangle of the association matrix, read by column. This function 
#' gives the pair of genes that each element of those vectors corresponds to.
#' 
#' @param p The number of genes in the pathway.
#' @return A matrix with p(p - 1)/2 rows and two columns. Each row contains
#' the positions (within the pathway) of the two genes connected by that edge; 
#' the first column is the larger of the two.
#' @keywords internal
edge_gene_index <- function(p) {
  index <- which(lower.tri(matrix(0, p, p)), arr.ind = TRUE)
  return(unname(index))
}

#' Check that edge-level results are available
#' 
#' Edge-level results are not stored for pathways whose permutation test was
#' stopped early if `keep_edges = "completed"` was used in 
#' \code{\link{dnapath}}. This function gives an informative error in that 
#' case.
#' 
#' @param x A 'dnapath' object from \code{\link{dnapath}}.
#' @return Returns TRUE (invisibly) if the edge-level results are available; 
#' otherwise an error is generated.
#' @keywords internal
check_edges_stored <- function(x) {
  if(is.null(x$pathway$nw1) || is.null(x$pathway$p_value_edges)) {
    stop("The edge-level results were not stored for this pathway, because ",
         "its permutation test was stopped early and `keep_edges = ",
         '"completed"` was used. Re-run dnapath() with `keep_edges = "all"` ',
         "to obtain them.")
  }
  invisible(TRUE)
}

#' Get the minimum alpha level for the permutation test
#' 
#' This method is used internally by several methods to determine the 
#' minimum significance threshold (alpha value) that can be applied to the 
#' permutation p-values obtained in the differential network analysis. 
#' 
#' With m permutations, the smallest p-value that can be obtained is 
#' 1 / (m + 1). For a 'dnapath_list' object, m is the number of permutations
#' that were requested (`n_perm`). For a single pathway (a 'dnapath' object), 
#' m is the number of permutations that were performed for that pathway, 
#' which is smaller than `n_perm` if its permutation test was stopped early 
#' (see the `early_stop` argument in \code{\link{dnapath}}).
#' @param x A 'dnapath_list' or 'dnapath' object from \code{\link{dnapath}}.
#' @return The minimum alpha level that can be used based on the number
#' of permutations performed in the analysis.
#' @export
#' @examples 
#' data(psoriasis)
#' data(psoriasis_pathways)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 5)
#' get_min_alpha(results) # 1 / (5 + 1) = 0.167
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' get_min_alpha(results) # 1 / (10 + 1) = 0.091
get_min_alpha <- function(x) {
  if(inherits(x, "dnapath")) {
    # Use the number of permutations performed for this pathway, if available.
    n_perm <- x$pathway$n_perm
    if(is.null(n_perm) || is.na(n_perm) || n_perm < 1) {
      n_perm <- x$param$n_perm
    }
    return(1 / (n_perm + 1))
  } else if(inherits(x, "dnapath_list")) {
    return(1 / (x$param$n_perm + 1))
  } else {
    return(NA)
  }
}
