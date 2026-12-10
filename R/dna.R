#' Differential Network Analysis Using Gene Pathways
#' 
#' Integrates pathways into the differential network analysis of gene expression 
#' data \insertCite{grimes19}{dnapath}.
#' 
#' @param x The gene expression data to be analyzed. This can be either (1) a 
#' list of two matrices or data frames that contain the gene expression profile 
#' from each of two populations (groups) -- with rows corresponding to samples
#' and columns to genes -- or (2) a single matrix or data frame 
#' that contains the expression profiles for both groups. For case (2), the 
#' `group_labels` argument must be specified to identify which rows belong to which 
#' group.
#' @param pathway_list A single vector or list of vectors containing gene names 
#' to indicate pathway membership. The vectors are used to subset the columns
#' of the matrices in `x`. A pathway list can be obtained using 
#' \code{\link{get_pathways}} or \code{\link{read_gmt}}. If NULL, then the entire expression 
#' dataset is analyzed as a single network (this approach is not recommended 
#' unless there are only a small number of genes).
#' @param group_labels If `x` is a single matrix or data frame, `group_labels` must 
#' be specified to label each row. `group_labels` is a matrix with each row 
#' corresponding to a row in `x`. This matrix may either (1) have a single column
#' containing the group label for each observation, or (2) individual columns 
#' representing each group with values in `[0, 1]` representing the probability 
#' that the patient in that row is in each group. In the latter case, if the 
#' rows do not sum to 1, then each entry will be divided by its row sum. 
#' @param network_inference A function used to infer the pathway network. It
#' should take in an n by p matrix and return a p by p matrix of association 
#' scores. (Built-in options include: \code{\link{run_aracne}}, 
#' \code{\link{run_bc3net}}, \code{\link{run_c3net}},
#' \code{\link{run_clr}}, \code{\link{run_corr}}, \code{\link{run_genie3}}, 
#' \code{\link{run_glasso}}, \code{\link{run_mrnet}},
#' \code{\link{run_pcor}}, and \code{\link{run_silencer}}.) 
#' Defaults to \code{\link{run_pcor}} for partial correlations.
#' @param n_perm The number of random permutations to perform during 
#' permutation testing. If `n_perm` is 0, the permutation tests are not 
#' performed and all p-values are `NA`.
#' If `n_perm` is larger than the number of possible permutations, `n_perm` will
#' be set to this value with a warning message.
#' @param lp The lp value used to compute differential connectivity
#' scores. (Note: If a vector is provided, then the results are returned as
#' a list of `dnapath_list` objects, one result for each value of `lp`. This 
#' option is available so that network inference methods only need to be run 
#' once for each pathway when multiple values of `lp` are being considered. This
#' may be useful when conducting simulation studies).
#' @param seed (Optional) Used to make the results reproducible. The seed is 
#' set once before the permutations are generated. It is then set again before 
#' each pathway is analyzed (to `seed + j` for the j-th pathway in 
#' `pathway_list`), so that network inference methods that use random numbers 
#' give the same results for a pathway regardless of the value of `mc.cores` 
#' and of which other pathways are in the list.
#' @param verbose Set to TRUE to turn on messages.
#' @param mc.cores The number of cores to use for running the differential
#' network analysis in parallel across pathways. On Mac and Linux this uses
#' \code{\link[parallel]{mclapply}}. On Windows, where forking is not 
#' available, a cluster of R sessions is created with 
#' \code{\link[parallel]{makeCluster}}; in that case `network_inference` must 
#' not depend on objects in the global environment, because the workers are 
#' fresh R sessions.
#' @param early_stop If TRUE (the default), the permutation test for a pathway 
#' stops early once it is clear that the pathway is not significant, using the 
#' sequential Monte Carlo procedure of \insertCite{besag91;textual}{dnapath}. 
#' Set to FALSE to always perform all `n_perm` permutations for every pathway.
#' See the section on sequential stopping below for a full description. 
#' @param n_exceed The number of permuted pathway scores that must be at least 
#' as large as the observed pathway score before the permutation test for that 
#' pathway is stopped. Only used if `early_stop` is TRUE. Defaults to 10.
#' @param keep_edges Either "all" (the default) or "completed". The edge-level
#' results (two association scores, a DC score, and two p-values for every pair 
#' of genes in a pathway) make up most of the size of the returned object. If
#' set to "completed", these are only stored for pathways whose permutation 
#' test ran to completion, and are dropped for pathways that were stopped early
#' (see `early_stop`). The edge-level summaries and plots are then unavailable 
#' for the early-stopped pathways; their pathway-level and gene-level results
#' are unaffected.
#' @param standardize If TRUE (the default), each gene is standardized within
#' each group before the networks are estimated and the permutation test is 
#' run, so that differences in a gene's mean expression or variance between 
#' the groups do not distort the test. Set to FALSE to use the data as they 
#' are, as in versions of dnapath before 1.0 and in 
#' \insertCite{grimes19;textual}{dnapath}. See the section on standardization
#' below.
#' @param ... Additional arguments are passed into the network inference function.
#' @return A 'dnapath_list' or 'dnapath' object containing results for each 
#' pathway in `pathway_list`. 
#' @section Differential connectivity scores:
#' A differential connectivity (DC) score summarizes how different the two 
#' groups' networks are over some set of gene-gene connections: it is a 
#' typical size of the change in association between the two groups, so a 
#' score of zero means the connections are identical in the two groups and
#' larger scores mean larger changes. 
#' 
#' Formally \insertCite{grimes19}{dnapath}, let \eqn{S^1} and \eqn{S^2} be 
#' the association scores estimated for the two groups, and let \eqn{E} be a 
#' set of gene pairs. For \eqn{p \ge 1} (the `lp` argument), the DC score is
#' \deqn{\delta_E(S^1, S^2) = \left(\frac{1}{|E|} \sum_{(i, j) \in E} |S^1_{ij} - S^2_{ij}|^p\right)^{1 / p},}{delta_E(S1, S2) = (sum_E |S1_ij - S2_ij|^p / |E|)^(1 / p),}
#' and for \eqn{0 < p < 1} the outer exponent \eqn{1 / p} is removed. The 
#' division by the number of pairs \eqn{|E|} makes the scores comparable 
#' across pathways of different sizes. Three choices of \eqn{E} are used: all 
#' pairs of genes in the pathway (the pathway score), all pairs that contain 
#' a given gene (the score for that gene), and a single pair (the score for 
#' that edge, which reduces to \eqn{|S^1_{ij} - S^2_{ij}|} when 
#' \eqn{p \ge 1}).
#' @section Sequential stopping of the permutation test:
#' Nearly all of the computing time is spent re-estimating the two networks on 
#' permuted data, yet for most pathways the conclusion is clear long before 
#' all `n_perm` permutations are finished. If the permuted data have already 
#' produced a pathway score as large as the observed one ten times in the 
#' first thirty permutations, then the pathway is not going to be significant;
#' the remaining permutations would only refine a p-value that is too large 
#' to act on. Sequential stopping spends the permutations where they matter: 
#' pathways that look significant receive all `n_perm` permutations, and 
#' pathways that are clearly not significant are dropped early.
#' 
#' Formally, the procedure is the sequential Monte Carlo test of 
#' \insertCite{besag91;textual}{dnapath}. Let \eqn{d} be the observed 
#' differential connectivity score of a pathway and let 
#' \eqn{d^*_1, d^*_2, \ldots} be the scores obtained from the permuted data, 
#' with the permutations visited in a random order. Fix the number of 
#' exceedances \eqn{h} (`n_exceed`) and the maximum number of permutations
#' \eqn{m} (`n_perm`). Permutations are performed one at a time until either 
#' \eqn{h} of the permuted scores satisfy \eqn{d^*_i \ge d}, or \eqn{m} 
#' permutations have been performed. Let \eqn{l} be the number of permutations 
#' performed and \eqn{g} the number of them with \eqn{d^*_i \ge d}. The
#' p-value of the pathway is
#' \deqn{p = h / l \quad \textrm{if } g = h,}{p = h / l  if g = h,} 
#' \deqn{p = (g + 1) / (m + 1) \quad \textrm{if } g < h.}{p = (g + 1) / (m + 1)  if g < h.}
#' The second case is the usual permutation p-value and occurs when the test 
#' ran to completion; the first case occurs when the test stopped at the 
#' \eqn{h}-th exceedance. \insertCite{besag91;textual}{dnapath} show that 
#' this is a valid p-value: under the null hypothesis, where the observed and 
#' permuted scores are exchangeable, \eqn{P(p \le \alpha) \le \alpha} for 
#' every \eqn{\alpha}, the same guarantee given by the usual permutation 
#' p-value.
#' 
#' Three consequences of this definition are useful in practice:
#' \itemize{
#'   \item A pathway that is stopped early has \eqn{p = h / l \ge h / m}. With
#'   the defaults (\eqn{h = 10}, \eqn{m = 100}), every early-stopped pathway 
#'   has a p-value of at least 0.1.
#'   \item A pathway that is not stopped early uses all \eqn{m} permutations, 
#'   and its p-value is identical to the one obtained with `early_stop = FALSE` 
#'   (for the same `seed`). Therefore, the set of pathways that are 
#'   significant at any level \eqn{\alpha < h / m} is the same with or 
#'   without sequential stopping; only the p-values of the non-significant 
#'   pathways are estimated with fewer permutations.
#'   \item A pathway whose true p-value is \eqn{p} needs about 
#'   \eqn{\min(h / p, m)} permutations. Increasing `n_exceed` makes the 
#'   p-values of non-significant pathways more precise (the relative standard 
#'   error of a stopped p-value is roughly \eqn{1 / \sqrt{h}}) at the cost of 
#'   more permutations.
#' }
#' 
#' The following assumptions and approximations apply:
#' \itemize{
#'   \item \strong{The stopping rule is applied to the pathway score only.} 
#'   The guarantee above holds for the pathway-level p-value. The gene-level 
#'   and edge-level p-values of an early-stopped pathway are computed from the 
#'   \eqn{l} permutations that were performed, as \eqn{(g' + 1) / (l + 1)} 
#'   where \eqn{g'} is the number of exceedances for that gene or edge 
#'   (and likewise for the step-down, monotonized p-values). These p-values 
#'   are coarser, since their smallest attainable value is \eqn{1 / (l + 1)}, 
#'   and they are approximate rather than exact, since \eqn{l} was 
#'   determined by the pathway score, which is correlated with the gene and 
#'   edge scores. If the gene-level or edge-level results of pathways that are 
#'   not themselves significant are of interest, use `early_stop = FALSE`.
#'   \item \strong{Permutations are visited in random order.} When all 
#'   possible permutations are enumerated (small sample sizes), their order is 
#'   randomized before the sequential procedure is applied.
#'   \item \strong{Multiple `lp` values.} If `lp` is a vector, the stopping 
#'   rule is applied separately for each value, and permutations continue 
#'   until the rule is met for all of them.
#'   \item If `n_exceed` is larger than `n_perm`, the stopping rule can never 
#'   be met and all permutations are performed.
#' }
#' 
#' The number of permutations that were performed for each pathway is stored
#' in the results (`n_perm` within each pathway's results), along with an 
#' indicator of whether the pathway was stopped early (`early_stop`).
#' @section Standardization within groups:
#' The question a differential network analysis asks is whether genes are 
#' *connected* differently in the two groups: whether they rise and fall 
#' together in a different way. It is not asking whether their average levels
#' or their variability differ; that is what a differential expression 
#' analysis asks. The permutation test, however, is sensitive to both. It 
#' shuffles the group labels, so each shuffled "group" is a mix of samples 
#' from the two real groups. If a gene's average expression differs between 
#' the groups, mixing them makes the genes with such differences look 
#' correlated with each other, even if the genes are not connected at all. 
#' The shuffled networks then differ for a reason that has nothing to do with
#' connectivity, and the test compares the real networks against the wrong 
#' baseline.
#' 
#' Formally, permuting the labels tests the null hypothesis that the two 
#' groups have the same joint distribution. The hypothesis of interest is 
#' weaker: the two groups have the same correlation structure, but each gene
#' may have a different mean and variance in each group. In simulations 
#' where the two groups had the same network, a difference in mean expression
#' made the test very conservative (pathways that are differentially 
#' expressed lost almost all power to detect differential connectivity), and
#' a difference in variance made it liberal (too many false positives).
#' 
#' With `standardize = TRUE`, each gene is centered and scaled within each 
#' group (to mean 0 and standard deviation 1) before the analysis. The 
#' permutation test then compares the groups' correlation structures. For 
#' network inference methods that depend only on the correlations or ranks
#' of the expression values within each group (such as \code{\link{run_pcor}},
#' \code{\link{run_corr}}, and the methods based on Spearman correlation), 
#' the estimated networks and the DC scores are unchanged; only the 
#' permutation test is affected. The mean expression shown in the summaries 
#' and plots is computed from the original data. 
#' 
#' The following assumptions and approximations apply:
#' \itemize{
#'   \item \strong{The test is approximate.} The permutation test of the 
#'   original data is exact. After standardizing, the samples are only 
#'   approximately interchangeable, since each group's means and standard 
#'   deviations are estimated from that group. In simulations with 40 to 100
#'   samples, the false positive rate stayed close to the nominal level; with
#'   very small groups the approximation may be poorer.
#'   \item \strong{Group probabilities.} If `group_labels` gives the 
#'   probability that each sample belongs to each group, the groups cannot 
#'   be standardized separately. Instead, each gene is centered using a model
#'   for its mean: the expected expression of a sample is 
#'   \eqn{w \mu_1 + (1 - w) \mu_2}, where \eqn{w} is its probability of 
#'   belonging to group 1 and \eqn{\mu_1} and \eqn{\mu_2} are estimated by 
#'   least squares. The genes are not scaled, because scaling based on the 
#'   group probabilities made the test liberal in simulations. With group 
#'   probabilities, differences in variance between the groups therefore make
#'   the test conservative, and a difference in mean expression still reduces
#'   power when many samples have uncertain group membership.
#' }
#' @references 
#' \insertRef{grimes19}{dnapath}
#' 
#' \insertRef{besag91}{dnapath}
#' @seealso 
#' \code{\link{filter_pathways}}, \code{\link{summary.dnapath_list}}
#' \code{\link{subset.dnapath_list}}, \code{\link{sort.dnapath_list}},
#' \code{\link{plot.dnapath}}, \code{\link{rename_genes}}
#' @export
#' @examples 
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' results
#' summary(results) # Summary over all pathways in the pathway list.
#' # Remove results for pathways with p-values above 0.2.
#' top_results <- filter_pathways(results, 0.2)
#' # Sort the top results by the pathway DC score.
#' top_results <- sort(top_results, by = "dc_score")
#' top_results
#' summary(top_results[[1]])  # Summary of pathway 1.
#' # Plot of the differential network for pathway 1.
#' if(requireNamespace("igraph", quietly = TRUE)) plot(results[[1]])
#' 
#' # Use ... to adjust arguments in the network inference function.
#' # For example, using run_corr() with method = "spearman":
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10,
#'                    network_inference = run_corr,
#'                    method = "spearman")
#' results
dnapath <- function(x, pathway_list, group_labels = NULL,
                network_inference = run_pcor, n_perm = 100, lp = 2, 
                seed = NULL, verbose = FALSE, mc.cores = 1, 
                early_stop = TRUE, n_exceed = 10, keep_edges = "all", 
                standardize = TRUE, ...) {
  
  #################################################################
  # Process the input. 
  # - Create a matrix of group probabilities from group_labels
  # - Coerce x into a matrix, if necessary.
  # - If pathway_list is a list, subset columns of x onto these genes.
  # - Check n_perm is not too large for the given sample size.
  #################################################################
  
  #
  # First process the group_labels argument, if provided.
  #
  if(!is.null(group_labels)) {
    # If group_labels is a vector, coerce into a matrix.
    if(is.null(dim(group_labels))) {
      group_labels <- matrix(group_labels, ncol = 1)
    }
    # If group_labels is a data frame, tibble, etc., coerce into matrix.
    group_labels <- tryCatch(as.matrix(group_labels),
                             error = function(e) 
                               stop("'group_labels' must be coercible into a matrix."))
    
    # Create the group probability matrix. Handle each type of input separately.
    if(ncol(group_labels) == 1) {
      if(is.numeric(group_labels)) {
        # If a numeric vector (of probabilities) was provided, then check that
        # the values are in [0, 1] and add the missing column.
        
        if(!all(group_labels >= 0 & group_labels <= 1)) {
          if(length(unique(as.vector(group_labels))) == 2) {
            stop("The values in `group_labels` appear to be two unique numbers. ",
                 "For discrete group labels, please use characters (such as the ",
                 "group names).")
          } else {
            stop("The values in `group_labels` must be in [0, 1].")
          }
        }
        group_prob <- matrix(0, nrow = nrow(group_labels), ncol = 2)
        group_prob[, 1] <- group_labels
        group_prob[, 2] <- 1 - group_labels
        
        # Add the group names, if provided. Otherwise, use "A" and "B".
        if(!is.null(colnames(group_labels))) {
          group_name <- colnames(group_labels)
          colnames(group_prob) <- c(group_name, paste("not", group_name))
        } else {
          colnames(group_prob) <- c("A", "B")
        }
      } else {
        # If a character vector was provided, then check that there are two unique
        # names and fill in the probability matrix with 1's and 0's.
        
        group_names <- as.character(unique(group_labels))
        if(length(unique(group_names)) != 2)
          stop("length(unique(group_labels)) = ", length(unique(group_names)), ", ",
               "expected to equal 2. For example, if the first n rows ",
               'are from group "a" and the last m rows are from group "b", then ',
               "'x' should contain n + m rows and 'group' may be the ",
               'vector c(rep("a", n), rep("b", m)).')
        group_prob <- matrix(0, nrow = nrow(group_labels), ncol = 2)
        group_prob[group_labels == group_names[1], 1] <- 1
        group_prob[group_labels == group_names[2], 2] <- 1
        colnames(group_prob) <- group_names
      }
      #
      # End of case with ncol(group_labels) = 1
      #
    } else if(ncol(group_labels) == 2) {
      if(!is.numeric(group_labels))
        stop("Argument `group_labels` should be numeric when provided as a ",
             "two column matrix.")
      row_totals <- rowSums(group_labels)
      if(any(group_labels < 0)) {
        stop("The values in `group_labels` should be non-negative.")
      }
      if(any(row_totals <= 0)) {
        stop("The rows in `group_labels` do not sum to a positive number.")
      }
      group_prob <- group_labels / row_totals
      
      #
      # End of case with ncol(group_labels) = 2
      #
    } else {
      stop("'group_labels' contains more than two columns.")
    }
  }
  
  #
  # Process x: handle the list and single matrix cases separately.
  #
  # Genes that are in only one of the two datasets (list input only).
  genes_in_one_group <- NULL
  
  if(inherits(x, "list")) {
    # Expecting x to be a list of two matrices.
    if(length(x) != 2) 
      stop("'x' is a list but does not contain two matrices.")
    if(!is.null(group_labels)) 
      warning("`group_labels` ignored when `x` is a list.")
    
    x <- lapply(x, function(mat) {
      tryCatch(as.matrix(mat),
               error = function(e) 
                 stop("'x' is a list, but as.matrix() failed on one of its elements."))
    })
    if(is.null(colnames(x[[1]])) || is.null(colnames(x[[2]]))) {
      stop("The gene expression data do not contain column names (genes names).")
    }
    
    gene_freq <- table(colnames(x[[1]]))
    if(any(gene_freq > 1)) {
      stop('Multiple columns found in `x[[1]]` for the following genes: "', 
           paste0(names(gene_freq)[which(gene_freq > 1)], collapse = '", "'), 
           '".', " The column names should be unique; one column per gene.")
    }
    gene_freq <- table(colnames(x[[2]]))
    if(any(gene_freq > 1)) {
      stop('Multiple columns found in `x[[2]]` for the following genes: "', 
           paste0(names(gene_freq)[which(gene_freq > 1)], collapse = '", "'), 
           '".', " The column names should be unique; one column per gene.")
    }
    
    # Save the group names, if there are any.
    group_names <- names(x)
    if(is.null(group_names)) 
      group_names <- c("1", "2")
    
    # Store the number of samples in each dataset.
    n <- c(nrow(x[[1]]), nrow(x[[2]]))
    
    # Create the group probabilities matrix.
    group_prob <- cbind(c(rep(1, n[1]), rep(0, n[2])), 
                         c(rep(0, n[1]), rep(1, n[2])))
    colnames(group_prob) <- group_names
    
    # Stack the two datasets: the rows of the first dataset followed by the 
    # rows of the second, with one column for every gene found in either. The
    # genes in both datasets come first, followed by the genes that are only
    # in the first dataset, then those only in the second. (The two datasets
    # are not joined with merge(), which would match up samples from the two 
    # groups whenever they have identical values for the shared genes.)
    genes_1 <- colnames(x[[1]])
    genes_2 <- colnames(x[[2]])
    genes_shared <- intersect(genes_1, genes_2)
    # Genes that are in only one dataset are given an expression of zero in
    # the other. These are kept track of so that a warning can be given if 
    # any of them are used in the analysis.
    genes_in_one_group <- c(setdiff(genes_1, genes_shared), 
                            setdiff(genes_2, genes_shared))
    genes_all <- c(genes_shared, genes_in_one_group)
    x_stacked <- matrix(0, nrow = sum(n), ncol = length(genes_all),
                        dimnames = list(NULL, genes_all))
    x_stacked[seq_len(n[1]), genes_1] <- x[[1]]
    x_stacked[n[1] + seq_len(n[2]), genes_2] <- x[[2]]
    x <- x_stacked

  } else {
    # First check that `group_labels` is provided.
    # The `group_prob` variable will have already been created.
    if(is.null(group_labels)) 
      stop("'group_labels' must be specified when 'x' is a single matrix.")
    
    # `x` is assumed to be a matrix, but allow data.frame, tibble, and other 
    # objects that are coercible to matrix.
    x <- tryCatch(as.matrix(x),
                  error = function(e) 
                    stop("'x' is not a list and as.matrix() failed."))
    
    # `group_labels` are already processed, so `group_prob` has been created.
    if(nrow(group_prob) != nrow(x))
      stop("The length of `group_labels` does not match the number of rows in `x`")

    gene_freq <- table(colnames(x))
    if(any(gene_freq > 1)) {
      stop('Multiple columns found in `x` for the following genes: "', 
           paste0(names(gene_freq)[which(gene_freq > 1)], collapse = '", "'), 
           '".', " The column names should be unique; one column per gene.")
    }
    
    if(all(group_prob %in% c(0, 1))) {
      # Rearrange rows of x with the first n[1] observations of group 1
      # followed by the n[2] observations from group 2.
      index_n1 <- which(group_prob[, 1] == 1)
      index_n2 <- which(group_prob[, 2] == 1)
      x <- x[c(index_n1, index_n2), , drop = FALSE]
      group_prob <- group_prob[c(index_n1, index_n2), , drop = FALSE]
    } else {
      # Rearrange rows of x in descending order of group 1 probability.
      index_order <- order(group_prob[, 1], decreasing = TRUE)
      x <- x[index_order, , drop = FALSE]
      group_prob <- group_prob[index_order, , drop = FALSE]
    }
  }
  
  #
  # `x` has been processed into a single matrix and `group_prob` is created.
  #
  
  # Check that `x` is numeric. 
  if(!is.numeric(x)) {
    stop("Non-numeric columns found in 'x'.")
  }
  # Store the data as doubles. Integer data (such as counts) would otherwise 
  # be converted every time a network is estimated.
  if(!is.double(x)) {
    storage.mode(x) <- "double"
  }
  
  # Fill in missing values with 0. (Note: is.na() is also TRUE for NaN.)
  index_na <- which(is.na(x))
  if(length(index_na) > 0) {
    warning("Setting ", length(index_na), " missing (NA or NaN) gene expression ",
            "values to 0.")
    x[index_na] <- 0
  }
  if(is.null(colnames(x))) {
    stop("The gene expression data do not contain column names (genes names).")
  }
  
  #
  # Initialize the permutations, which is stored as an N by n_perm matrix.
  #
  
  # Set seed for reproducibility, if one is provided.
  if(!is.null(seed))
    set.seed(seed)
    
  #
  # If group labels are provided (i.e. all probabilities are either 1 or 0),
  # then a permutation is a new choice of which samples are in group 1. The
  # permutations are sampled without replacement and exclude the observed 
  # labeling, so that no permutation is wasted by repeating another one or by
  # only rearranging samples within their own groups.
  #
  N <- nrow(x)
  if(!is.numeric(n_perm) || length(n_perm) != 1 || is.na(n_perm) || n_perm < 0) {
    stop("`n_perm` must be a non-negative integer.")
  }
  if(n_perm == 0) {
    # No permutation testing is performed.
    if(all(group_prob[, 1] == 1 | group_prob[, 1] == 0)) {
      n <- colSums(group_prob) # Sample size within each group.
    } else {
      n <- nrow(x) # Total sample size.
    }
    permutations <- matrix(0L, nrow = N, ncol = 0)
  } else if(all(group_prob[, 1] == 1 | group_prob[, 1] == 0)) {
    n <- colSums(group_prob) # Sample size within each group.
    # Check that n_perm is achievable with given sample size. A permutation
    # is a choice of which n[1] of the N rows are labeled as group 1. If the
    # sample sizes are equal, then a split and its complement give the same
    # pair of networks, so only half of the splits are distinct. The observed
    # split is excluded from the count.
    n_splits <- choose(N, n[1])
    if(n[1] == n[2]) {
      n_splits <- n_splits / 2
    }
    n_perm_max <- n_splits - 1
    if(n_perm_max < n_perm) {
      warning("Only ", n_perm_max, " permutations are possible with the given ",
              "sample size. Setting 'n_perm' to this value.")
      n_perm <- n_perm_max
    }
    
    if(n_perm >= n_perm_max) {
      # All possible splits are requested, so enumerate them exactly. Each 
      # column of `splits` contains the rows that are assigned to group 1.
      splits <- combn(1:N, n[1])
      if(n[1] == n[2]) {
        # The k-th split is the complement of the k-th from last split, so the 
        # first half of the columns contains every distinct split once.
        splits <- splits[, 1:(ncol(splits) / 2), drop = FALSE] 
      }
      splits <- splits[, -1, drop = FALSE] # The first column is 1:n[1].
    } else {
      # Sample `n_perm` distinct splits, none equal to the observed one.
      splits <- sample_splits(N, n[1], n_perm)
    }
    # The rows of `x` are arranged so that the first n[1] are from group 1. 
    # Each split is turned into a permutation `perm` of the rows of 
    # `group_prob` such that `group_prob[perm, ]` labels exactly the rows 
    # in the split as group 1.
    permutations <- apply(splits, 2, function(split) {
      order(c(split, setdiff(1:N, split)))
    })
    if(is.null(dim(permutations))) {
      permutations <- matrix(permutations, nrow = N)
    }
  } else { # `group_prob` contains probabilities.
    n <- nrow(x) # Total sample size.
    n_perm_max <- factorial(N) - 1
    if(n_perm_max < n_perm) {
      warning("Only ", n_perm_max, " permutations are possible with the given ",
              "sample size. Setting 'n_perm' to this value.")
      n_perm <- n_perm_max
    }
    if(n_perm_max == n_perm) {
      # Obtain all the permutations.
      permutations <- all_permutations(N)
      permutations <- permutations[, -1, drop = FALSE] # The first column is 1:N.
    } else {
      # Sample `n_perm` distinct permutations (randomization test).
      permutations <- sample_permutations(N, n_perm)
    }
  }
  
  if(!is.logical(early_stop) || length(early_stop) != 1 || is.na(early_stop)) {
    stop("`early_stop` must be either TRUE or FALSE.")
  }
  if(!is.numeric(n_exceed) || length(n_exceed) != 1 || is.na(n_exceed) || 
     n_exceed < 1) {
    stop("`n_exceed` must be a positive integer.")
  }
  n_exceed <- ceiling(n_exceed)
  if(!is.character(keep_edges) || length(keep_edges) != 1 ||
     !(keep_edges %in% c("all", "completed"))) {
    stop('`keep_edges` must be either "all" or "completed".')
  }
  if(!is.logical(standardize) || length(standardize) != 1 || is.na(standardize)) {
    stop("`standardize` must be either TRUE or FALSE.")
  }
  if(early_stop && ncol(permutations) > 1) {
    # The sequential stopping rule requires the permutations to be visited in
    # a random order. This is already true if they were randomly sampled, but
    # not if all possible permutations were enumerated.
    permutations <- permutations[, sample(ncol(permutations)), drop = FALSE]
  }
  
  #################################################################
  # Perform dnapath over each pathway in the pathway list.
  #################################################################
  if(is.null(pathway_list)) {
    # If no pathway list is provided, use all the genes in the dataset.
    pathway_list <- list(colnames(x))
  } else if(!is.list(pathway_list)) {
    # If a single pathway is provided, coerce it into a list.
    pathway_list <- list(pathway_list)
  }
  
  # Make sure there are no duplicate genes in any pathway.
  pathway_list <- lapply(pathway_list, unique)
  
  # Subset `x` onto the genes within the pathway list.
  # Subset the expression data onto those genes contained in pathways.
  genes <- unique(unlist(pathway_list))
  n_total_genes <- ncol(x)
  data_genes <- colnames(x)
  x <- x[, data_genes %in% genes, drop = FALSE]
  gene_names <- colnames(x)
  
  n_in_one_group <- sum(genes_in_one_group %in% gene_names)
  if(n_in_one_group > 0) {
    warning(n_in_one_group, " of the genes in the pathway list are present in ",
            "only one of the two datasets in `x`. Their expression is set to 0 ",
            "in the other group, which can create differences in connectivity ",
            "that are due only to the missing data. Consider removing these ",
            "genes from both datasets.")
  }
  
  if(length(gene_names) == 0) 
    stop("None of the genes in `x` are in any pathway in `pathway_list`. Check ",
         "that the column names of `x` and the genes in `pathway_list` use the ",
         "same type of gene identifier (for example, both Entrez gene IDs or ",
         "both gene symbols). get_pathways() can return either type using its ",
         "`id_type` argument, and rename_genes() can convert a pathway list. ",
         "For example, the column names of `x` start with: ", 
         paste(head(data_genes, 3), collapse = ", "), "; and the genes ",
         "in `pathway_list` start with: ", 
         paste(head(unlist(pathway_list, use.names = FALSE), 3), 
               collapse = ", "), ".")
  
  # Locate the columns of `x` for the genes in each pathway. All pathways are
  # matched against the gene names in a single pass, rather than searching 
  # through all of the gene names once per pathway.
  n_pathways <- length(pathway_list)
  gene_index <- match(unlist(pathway_list, use.names = FALSE), gene_names)
  pathway_index <- split(gene_index, 
                         factor(rep(seq_len(n_pathways), lengths(pathway_list)),
                                levels = seq_len(n_pathways)))
  pathway_index <- lapply(unname(pathway_index), function(index) {
    sort(index[!is.na(index)])
  })
  
  # The data used to estimate the networks and run the permutation test. By
  # default, each gene is standardized within each group, so that differences
  # in mean expression or variance between the groups do not affect the test
  # (see the section on standardization in ?dnapath). The original data are
  # kept for summarizing the results (for example, the mean expression).
  x_analysis <- if(standardize) standardize_groups(x, group_prob) else x
  
  # The pathways are analyzed in order of decreasing size. The time needed for
  # a pathway grows quickly with its size, and the parallel workers are 
  # assigned pathways in turn (first pathway to the first worker, second to
  # the second, and so on), so this ordering spreads the large pathways evenly
  # across the workers. The results are put back into the original order.
  task_order <- order(lengths(pathway_index), decreasing = TRUE)
  
  # A label for each pathway, used to report which pathway an error came from.
  pathway_labels <- paste0("pathway ", seq_len(n_pathways))
  if(!is.null(names(pathway_list))) {
    pathway_labels <- paste0(pathway_labels, ' ("', names(pathway_list), '")')
  }
  
  # If the network inference method will fall back on run_corr() because a
  # package is missing, say so once here rather than in every parallel worker.
  check_inference_packages(network_inference)

  use_psock <- (mc.cores > 1) &&
    (.Platform$OS.type == "windows" || isTRUE(getOption("dnapath.use_psock")))
  if(use_psock) {
    # Forking is not available on Windows, so a cluster of R sessions is used
    # instead. Each task carries only the columns of `x` for its own pathway.
    cl <- parallel::makeCluster(mc.cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    # The workers are new R sessions. Give them this session's library
    # paths, led by the library that this copy of dnapath was loaded from, so
    # that they load the same installed copy (for example, one loaded with
    # `library(dnapath, lib.loc = ...)`). A source directory, as used by
    # devtools::load_all(), is not an installed package and is not added.
    lib_paths <- .libPaths()
    pkg_path <- getNamespaceInfo("dnapath", "path")
    if(file.exists(file.path(pkg_path, "Meta", "package.rds"))) {
      lib_paths <- unique(c(dirname(pkg_path), lib_paths))
    }
    # (`.libPaths` itself cannot be sent to the workers: it keeps the paths in
    # its own environment, which would be copied along with it. Instead, a
    # function is sent that calls the worker's own `.libPaths`. Its
    # environment is the base environment, so that nothing else is copied.)
    set_lib_paths <- function(paths) .libPaths(paths)
    environment(set_lib_paths) <- baseenv()
    parallel::clusterCall(cl, set_lib_paths, lib_paths)
    tasks <- lapply(task_order, function(j) {
      list(x = x_analysis[, pathway_index[[j]], drop = FALSE],
           pathway = pathway_list[[j]],
           pathway_genes = pathway_index[[j]],
           label = pathway_labels[j],
           seed = if(is.null(seed)) NULL else seed + j)
    })
    results <- parallel::clusterApplyLB(
      cl, tasks, dna_pathway_task, group_prob = group_prob, 
      network_inference = network_inference, permutations = permutations, 
      lp = lp, verbose = verbose, early_stop = early_stop, 
      n_exceed = n_exceed, keep_edges = keep_edges, ...)
  } else {
    run_pathway <- function(j) {
      # Set a seed that is specific to this pathway, so that any random 
      # numbers used by the network inference method do not depend on the 
      # order in which the pathways are analyzed or the number of cores.
      if(!is.null(seed)) {
        set.seed(seed + j)
      }
      tryCatch(
        dna_pathway(x_analysis, pathway_list[[j]], group_prob, network_inference, 
                    permutations, lp = lp, verbose = verbose, 
                    early_stop = early_stop, n_exceed = n_exceed, 
                    keep_edges = keep_edges, 
                    pathway_genes = pathway_index[[j]], ...),
        error = function(e) {
          stop("The analysis failed for ", pathway_labels[j], ": ", 
               conditionMessage(e), call. = FALSE)
        })
    }
    if(mc.cores > 1) {
      # If an error occurs in a forked process, mclapply() gives a generic
      # warning and returns the error as an object. The warning is muffled 
      # here, and the error is raised below with its original message.
      results <- withCallingHandlers(
        parallel::mclapply(task_order, run_pathway, mc.cores = mc.cores),
        warning = function(w) {
          if(grepl("encountered errors in user code", conditionMessage(w))) {
            invokeRestart("muffleWarning")
          }
        })
      is_error <- vapply(results, inherits, logical(1), what = "try-error")
      if(any(is_error)) {
        error <- results[[which(is_error)[1]]]
        condition <- attr(error, "condition")
        stop(if(is.null(condition)) as.character(error) else conditionMessage(condition),
             call. = FALSE)
      }
      # A forked process that is terminated (for example, by running out of
      # memory) returns NULL. That is otherwise only expected for pathways 
      # with fewer than two genes in the data.
      is_lost <- vapply(results, is.null, logical(1)) & 
        (lengths(pathway_index)[task_order] >= 2)
      if(any(is_lost)) {
        stop("No results were returned for ", sum(is_lost), " pathway(s), ",
             "including ", pathway_labels[task_order[which(is_lost)[1]]], 
             ". A parallel worker may have been terminated (for example, by ",
             "running out of memory). Try again with a smaller `mc.cores`.")
      }
    } else {
      results <- lapply(task_order, run_pathway)
    }
  }
  results_by_pathway <- vector("list", n_pathways)
  results_by_pathway[task_order] <- results
  names(results_by_pathway) <- names(pathway_list)
  
  # Warn if the network inference method returned any non-finite values.
  n_nonfinite <- sum(vapply(results_by_pathway, function(result) {
    isTRUE(attr(result, "nonfinite"))
  }, logical(1)))
  if(n_nonfinite > 0) {
    warning("The network inference method returned non-finite association ",
            "scores (NA, NaN, or Inf) for ", n_nonfinite, " pathway(s). These ",
            "were set to 0.")
    results_by_pathway <- lapply(results_by_pathway, function(result) {
      attr(result, "nonfinite") <- NULL
      result
    })
  }
  
  # Determine which pathways returned results.
  index_null <- which(sapply(results_by_pathway, is.null))
  index_pathways <- setdiff(1:length(pathway_list), index_null) 
  
  # If all pathways returned NULL results, stop here and return NULL.
  if(length(index_null) == n_pathways) {
    warning("No pathways were present in the gene expression data. ",
            "Note: this may be due to different gene names used in ",
            "the pathway list and the expression data.")
    return(NULL)
  }
  
  # Count the number of pathways containing each gene.
  counts <- tabulate(unlist(pathway_index[index_pathways], use.names = FALSE), 
                     nbins = length(gene_names))
  
  
  # If multiple lp values were used, we will re-arrange the results as a list 
  # of  dnapath_list objects by lp value.
  results_by_lp <- vector("list", length(lp))
  
  if(length(lp) == 1) {
    # lapply() is used later to handle the multiple lp values case.
    # The pathway results are made into a list so that the indexing works later.
    results_by_pathway <- lapply(results_by_pathway, function(results) list(results))
  }
  
  for(i in 1:length(lp)) {
    # Extract the dnapath results for the i'th lp value.
    results_by_lp[[i]] <- list(pathway = NA, param = NA)
    results_by_lp[[i]]$pathway <- 
      lapply(results_by_pathway, function(results) results[[i]]$pathway)
    results_by_lp[[i]]$param <- 
      list(gene_names = gene_names,
           n_pathways = n_pathways,
           n_total_genes = n_total_genes,
           n_pathways_containing_gene = counts,
           n = n,
           groups = colnames(group_prob),
           group_prob = group_prob,
           network_inference = network_inference,
           n_perm = n_perm,
           early_stop = early_stop,
           n_exceed = n_exceed,
           keep_edges = keep_edges,
           standardize = standardize,
           lp = lp[i],
           seed = seed,
           x = x,
           extra_params = list(...))
    
    # Add pathway name to each result, if pathway_list is named.
    if(!is.null(names(pathway_list))) {
      for(j in index_pathways) {
        results_by_lp[[i]]$pathway[[j]]$name <- names(pathway_list)[j]
      }
    } 
    
    class(results_by_lp[[i]]) <- "dnapath_list"
    if(n_pathways == 1) {
      # Subset on first pathway, which will turn this into a "dnapath" object.
      results_by_lp[[i]] <- results_by_lp[[i]][[1]]
    }
  }
  
  # Remove pathways that returned NULL results.
  if(length(index_null) > 0) {
    results_by_lp <- lapply(results_by_lp, function(results) {
      results <- results[-index_null]
      return(results)
    })
  }
  
  if(length(lp) == 1) {
    results_by_lp <- results_by_lp[[1]]
  } else {
    names(results_by_lp) <- paste0("lp = ", lp)
  }
  
  return(results_by_lp)
}



#' Differential network analysis on a single pathway
#' 
#' This is an internal function used by \code{\link{dnapath}} to conduct
#' the differential network analysis on a single pathway.
#' 
#' @param x The gene expression data to be analyzed. Assumed to already be
#' processed by \code{\link{dnapath}}
#' @param pathway A single vector containing gene names.
#' @param group_prob A matrix with number of rows equal to the 
#' number of rows in `x` and two columns, each containing the probability that
#' a given observation belongs to each group.
#' @param network_inference A function used to infer the pathway network. 
#' @param permutations A matrix containing the permutations to perform during 
#' permutation testing. If `NULL`, the permutation tests are not performed.
#' @param lp The lp value used to compute differential connectivity
#' scores. (Note: If a vector is provided, then the results are returned as
#' a list of `dnapath_list` objects, one result for each value of `lp`. This 
#' option is available so that network inference methods only need to be run 
#' once for each pathway when multiple values of `lp` are being considered. This
#' may be useful when conducting simulation studies).
#' @param verbose Set to TRUE to turn on messages.
#' @param early_stop If TRUE, the permutations stop once `n_exceed` of the 
#' permuted pathway scores are at least as large as the observed pathway 
#' score. See \code{\link{dnapath}} for details.
#' @param n_exceed The number of exceedances required to stop early.
#' @param keep_edges Either "all" or "completed". If "completed", the 
#' edge-level results are not stored if the pathway was stopped early.
#' @param pathway_genes (Optional) The indices of the columns in `x` that 
#' correspond to the genes in the pathway. If NULL, these are found by 
#' matching `pathway` to the column names of `x`.
#' @param subset_x If FALSE, then `x` is assumed to already contain only the
#' columns for the genes in the pathway.
#' @param ... Additional arguments are passed into the network inference function.
#' @return A list containing the results of the differential network analysis
#' for a single pathway. If the network inference method returned any 
#' non-finite association scores (which are set to 0), the list has the 
#' attribute `nonfinite` set to TRUE.
#' @keywords internal
dna_pathway <- function(x, pathway, group_prob, network_inference, permutations, 
                        lp = 2, verbose = FALSE, early_stop = FALSE, 
                        n_exceed = 10, keep_edges = "all", 
                        pathway_genes = NULL, subset_x = TRUE, ...) {
  
  #################################################################
  # Run differential network analysis on the pathway
  #################################################################
  
  if(is.null(pathway_genes)) {
    pathway_genes <- which(colnames(x) %in% pathway)
  }
  if(length(pathway_genes) < 2) {
    if(verbose)
      cat("Fewer than two genes are expressed in a pathway. Returning NULL.\n")
    return(NULL)
  }
  
  if(subset_x) {
    x <- x[, pathway_genes, drop = FALSE]
  }
  # Store the number of genes in the pathway. Note: this is the size of the
  # pathway, which may be larger than the number of genes analyzed
  # (length(pathway_genes)) if some of its genes are not in the data. The
  # summary table reports the number analyzed as `n_genes` and this value as
  # `pathway_size`.
  n_genes <- length(pathway)
  
  n_perm <- ncol(permutations)
  if(is.null(n_perm)) {
    n_perm <- 0 # No permutations were provided.
  }
  p <- ncol(x) # Total number of genes in union.
  n_lp <- length(lp)
  
  # Estimate the network for each group using the original data.
  scores_1 <- network_inference(x, weights = group_prob[, 1], ...)
  scores_2 <- network_inference(x, weights = group_prob[, 2], ...)
  
  # Check the output of the network inference method. Non-finite association 
  # scores are set to 0, and this is reported back to dnapath().
  has_nonfinite <- FALSE
  check_scores <- function(scores) {
    if(!is.matrix(scores) || !is.numeric(scores) || 
       nrow(scores) != p || ncol(scores) != p) {
      stop("The network inference method must return a p by p numeric matrix ",
           "of association scores, where p is the number of genes (columns) ",
           "in the data it is given.")
    }
    # (The sum is finite only if every score is finite. This check is used 
    # because it does not create a temporary matrix, and it is run twice for
    # every permutation.)
    if(!is.finite(sum(scores))) {
      scores[!is.finite(scores)] <- 0
      has_nonfinite <<- TRUE
    }
    return(scores)
  }
  scores_1 <- check_scores(scores_1)
  scores_2 <- check_scores(scores_2)
  
  # Compute the DC scores of the pathway, genes, and edges for each lp in lp.
  d_list <- lapply(lp, function(lp) dc_scoresC(scores_1, scores_2, lp = lp))
  d_path_list <- lapply(d_list, function(d) d$pathway)
  d_gene_list <- lapply(d_list, function(d) d$genes)
  d_edge_list <- lapply(d_list, function(d) d$edges)
  
  # Obtain ranks of original DC scores for monotonization.
  d_gene_ranks <- lapply(d_gene_list, function(d_gene) order(d_gene, decreasing = TRUE))
  d_edge_ranks <- lapply(d_edge_list, function(d_edge) order(d_edge, decreasing = TRUE))
  
  # The step-down procedure visits the genes (or edges) in increasing order
  # of their original scores. These orderings are fixed across permutations,
  # so they are computed once here.
  d_gene_up <- lapply(d_gene_ranks, rev)
  d_edge_up <- lapply(d_edge_ranks, rev)
  
  # Initialize the counts used to compute p-values. These count the number of
  # times a permuted score is at least as large as the original score; each 
  # starts at 1 to account for the original data.
  pval_path_list <- lapply(lp, function(lp) 1)
  pval_gene_list <- lapply(lp, function(lp) rep(1, p))
  pval_edge_list <- lapply(lp, function(lp) rep(1, p * (p - 1) / 2))
  
  pval_gene_list_mono <- lapply(lp, function(lp) rep(1, p))
  pval_edge_list_mono <- lapply(lp, function(lp) rep(1, p * (p - 1) / 2))
  
  # Save inferred networks.
  nw1 <- scores_1[lower.tri(scores_1)]
  nw2 <- scores_2[lower.tri(scores_2)]
  
  # Track, for each lp, the number of permutations that were used and whether 
  # the sequential stopping rule was met.
  n_perm_used <- rep(n_perm, n_lp)
  is_stopped <- rep(FALSE, n_lp)
  
  # If inferred networks are empty, then quit without running permutation test.
  if(all(scores_1 == 0) && all(scores_2 == 0)) {
    if(verbose)
      cat("Inferred network is empty. Permutation test not performed.\n")
    n_perm <- 0 # Only original data were considered.
  } else if(n_perm > 0) {
    # Iterate over each permutation.
    for(i in 1:n_perm) {
      # Permute the rows of the group probabilities and re-estimate the networks.
      group_prob_perm <- group_prob[permutations[, i], ]
      scores_1 <- check_scores(
        network_inference(x, weights = group_prob_perm[, 1], ...))
      scores_2 <- check_scores(
        network_inference(x, weights = group_prob_perm[, 2], ...))

      for(k in which(!is_stopped)) {
        # Calculate all of the scores for the permuted data, and add one to 
        # each count where the permuted score is at least as large as the 
        # original. For the step-down p-values of genes and edges, the 
        # permuted score is replaced by the max of the permuted scores over 
        # all genes (or edges) with an original score no larger than its own.
        # (There is only one pathway score, so no step-down adjustment 
        # applies to it.) 
        counts <- update_countsC(
          scores_1, scores_2, lp[[k]], 
          d_path_list[[k]], d_gene_list[[k]], d_edge_list[[k]], 
          d_gene_up[[k]], d_edge_up[[k]], 
          pval_gene_list[[k]], pval_edge_list[[k]], 
          pval_gene_list_mono[[k]], pval_edge_list_mono[[k]])
        pval_path_list[[k]] <- pval_path_list[[k]] + counts$path
        pval_gene_list[[k]] <- counts$genes
        pval_edge_list[[k]] <- counts$edges
        pval_gene_list_mono[[k]] <- counts$genes_mono
        pval_edge_list_mono[[k]] <- counts$edges_mono
        
        # Sequential stopping rule (Besag and Clifford, 1991): stop once the
        # permuted pathway score has matched or exceeded the original score 
        # `n_exceed` times. (The count starts at 1, hence the `- 1`.)
        if(early_stop && (pval_path_list[[k]] - 1 >= n_exceed)) {
          is_stopped[k] <- TRUE
          n_perm_used[k] <- i
        }
      }
      
      if(all(is_stopped)) {
        break
      }
    }
  }
  
  # If no permutation testing is done, set p-values to NA.
  if(n_perm == 0) {
    n_perm_used <- rep(0, n_lp)
    pval_path_list <- lapply(pval_path_list, function(pval) NA)
    pval_gene_list <- lapply(pval_gene_list, function(pval) NA)
    pval_edge_list <- lapply(pval_edge_list, function(pval) NA)
    
    pval_gene_list_mono <- lapply(pval_gene_list_mono, function(pval) NA)
    pval_edge_list_mono <- lapply(pval_edge_list_mono, function(pval) NA)
  } else {
    for(k in 1:n_lp) {
      # The number of permutations performed for this lp.
      m <- n_perm_used[k]
      
      if(is_stopped[k]) {
        # The permutations stopped at the `n_exceed`-th exceedance, which 
        # occurred on permutation m. The sequential p-value is n_exceed / m.
        pval_path_list[[k]] <- (pval_path_list[[k]] - 1) / m
      } else {
        pval_path_list[[k]] <- pval_path_list[[k]] / (m + 1)
      }
      pval_gene_list[[k]] <- pval_gene_list[[k]] / (m + 1)
      pval_edge_list[[k]] <- pval_edge_list[[k]] / (m + 1)
      
      # Enforce monotonicity of the step-down p-values.
      index <- d_gene_ranks[[k]]
      pval_gene_list_mono[[k]] <- 
        cummax(pval_gene_list_mono[[k]][index] / (m + 1))[order(index)]
      index <- d_edge_ranks[[k]]
      pval_edge_list_mono[[k]] <- 
        cummax(pval_edge_list_mono[[k]][index] / (m + 1))[order(index)]
    }
  }
  
  results <- vector("list", n_lp)
  for(i in 1:n_lp) {
    # The edge-level results make up most of the size of the results, since
    # their number grows with the square of the pathway size. 
    store_edges <- (keep_edges == "all") || !is_stopped[i]
    results[[i]] <- 
      list(pathway = list(name = NULL,
                          genes = pathway_genes,
                          n_genes = n_genes,
                          p_value_path = pval_path_list[[i]],
                          p_value_genes = pval_gene_list[[i]],
                          p_value_edges = 
                            if(store_edges) pval_edge_list[[i]] else NULL,
                          # With a single pathway score, the step-down p-value 
                          # is the same as the unadjusted p-value.
                          p_value_path_mono = pval_path_list[[i]],
                          p_value_genes_mono = pval_gene_list_mono[[i]],
                          p_value_edges_mono = 
                            if(store_edges) pval_edge_list_mono[[i]] else NULL,
                          d_pathway = d_path_list[[i]],
                          d_genes = d_gene_list[[i]],
                          d_edges = if(store_edges) d_edge_list[[i]] else NULL,
                          nw1 = if(store_edges) nw1 else NULL,
                          nw2 = if(store_edges) nw2 else NULL,
                          n_perm = n_perm_used[i],
                          early_stop = is_stopped[i]),
           param = NULL)
  }
  
  # If only one lp is considered, unlist over lp.
  if(length(results) == 1) {
    results <- results[[1]]
  }
  
  if(has_nonfinite) {
    attr(results, "nonfinite") <- TRUE
  }
  
  return(results)
}

#' Sample distinct splits of the samples into two groups
#' 
#' This is an internal function used by \code{\link{dnapath}} to generate the
#' permutations when the group labels are known. A split is a choice of which 
#' `n1` of the `N` samples are labeled as group 1. The splits are sampled 
#' without replacement, and the observed split (samples `1:n1`) is never 
#' returned. If the two groups are the same size, then a split and its 
#' complement are counted as the same split, since they give the same pair of
#' networks.
#' 
#' @param N The total number of samples.
#' @param n1 The number of samples in group 1.
#' @param n_perm The number of splits to sample. This must be smaller than the
#' number of distinct splits (excluding the observed one).
#' @return A matrix with `n1` rows and `n_perm` columns. Each column contains
#' the samples assigned to group 1.
#' @keywords internal
sample_splits <- function(N, n1, n_perm) {
  is_equal_size <- (2 * n1 == N)
  
  if(choose(N, n1) <= 1e5) {
    # There are few enough splits to list them all and sample from the list.
    splits <- combn(N, n1)
    if(is_equal_size) {
      # The first half of the columns contains every distinct split once.
      splits <- splits[, 1:(ncol(splits) / 2), drop = FALSE] 
    }
    splits <- splits[, -1, drop = FALSE] # The first column is 1:n1.
    return(splits[, sample.int(ncol(splits), n_perm), drop = FALSE])
  }
  
  # Otherwise, draw splits at random and discard any that repeat an earlier 
  # one or that are equal to the observed split. Each split is identified by a
  # key; for groups of equal size, the half that contains sample 1 is used so
  # that a split and its complement have the same key.
  get_key <- function(split) {
    in_split <- logical(N)
    in_split[split] <- TRUE
    if(is_equal_size && !in_split[1]) {
      in_split <- !in_split
    }
    paste(which(in_split), collapse = ",")
  }
  keys <- paste(1:n1, collapse = ",") # The observed split.
  splits <- matrix(0L, nrow = n1, ncol = 0)
  while(ncol(splits) < n_perm) {
    new_splits <- matrix(replicate(n_perm - ncol(splits), sample.int(N, n1)), 
                         nrow = n1)
    new_keys <- apply(new_splits, 2, get_key)
    is_new <- !duplicated(new_keys) & !(new_keys %in% keys)
    splits <- cbind(splits, new_splits[, is_new, drop = FALSE])
    keys <- c(keys, new_keys[is_new])
  }
  return(splits)
}

#' Sample distinct permutations of the samples
#' 
#' This is an internal function used by \code{\link{dnapath}} to generate the
#' permutations when the group labels are probabilities. The permutations are 
#' sampled without replacement, and the identity permutation is never returned.
#' 
#' @param N The number of samples.
#' @param n_perm The number of permutations to sample. This must be smaller 
#' than `N! - 1`.
#' @return A matrix with `N` rows and `n_perm` columns. Each column is a 
#' permutation of `1:N`.
#' @keywords internal
sample_permutations <- function(N, n_perm) {
  if(N <= 7) {
    # There are few enough permutations to list them all.
    permutations <- all_permutations(N)[, -1, drop = FALSE]
    return(permutations[, sample.int(ncol(permutations), n_perm), drop = FALSE])
  }
  
  # Otherwise, draw permutations at random and discard any that repeat an
  # earlier one or that leave the samples unchanged.
  keys <- paste(1:N, collapse = ",")
  permutations <- matrix(0L, nrow = N, ncol = 0)
  while(ncol(permutations) < n_perm) {
    new_perms <- matrix(replicate(n_perm - ncol(permutations), sample.int(N)), 
                        nrow = N)
    new_keys <- apply(new_perms, 2, paste, collapse = ",")
    is_new <- !duplicated(new_keys) & !(new_keys %in% keys)
    permutations <- cbind(permutations, new_perms[, is_new, drop = FALSE])
    keys <- c(keys, new_keys[is_new])
  }
  return(permutations)
}

#' All permutations of the first n integers
#' 
#' @param n A positive integer.
#' @return A matrix with n rows and n! columns. Each column is a permutation 
#' of 1:n, and the columns are in lexicographic order (so the first column 
#' is 1:n).
#' @keywords internal
all_permutations <- function(n) {
  if(n <= 1) {
    return(matrix(1L, nrow = 1, ncol = 1))
  }
  # Each permutation of 1:n is a first element i followed by a permutation of 
  # the remaining n - 1 elements.
  sub <- all_permutations(n - 1)
  perms <- lapply(1:n, function(i) {
    rbind(i, matrix((1:n)[-i][sub], nrow = n - 1), deparse.level = 0)
  })
  return(do.call(cbind, perms))
}

#' Standardize the genes within each group
#' 
#' This is an internal function used by \code{\link{dnapath}} when 
#' `standardize = TRUE`. See the section on standardization in 
#' \code{\link{dnapath}} for the reasons and for the evidence behind each 
#' choice.
#' 
#' If every sample belongs to one group (all group probabilities are 0 or 1),
#' each gene is centered and scaled within each group to have mean 0 and 
#' standard deviation 1. A gene that is constant within a group is set to 0 
#' in that group.
#' 
#' If the group labels are probabilities, each gene is centered using a 
#' model for its mean: the expected value of sample i is 
#' \eqn{w_i \mu_1 + (1 - w_i) \mu_2}, where \eqn{w_i} is the probability that
#' the sample belongs to group 1. The group means \eqn{\mu_1} and \eqn{\mu_2}
#' are estimated by least squares (regressing the gene on \eqn{w} and 
#' \eqn{1 - w}), and the residuals are used. The genes are not scaled.
#' 
#' @param x A matrix of gene expression data (samples by genes).
#' @param group_prob A two-column matrix of group probabilities.
#' @return The standardized matrix, with the same dimensions and names.
#' @keywords internal
standardize_groups <- function(x, group_prob) {
  w <- group_prob[, 1]
  
  if(all(w == 0 | w == 1)) {
    for(k in c(1, 0)) {
      rows <- which(w == k)
      if(length(rows) == 0) next
      xk <- x[rows, , drop = FALSE]
      center <- colMeans(xk)
      xk <- sweep(xk, 2, center, "-")
      scale <- if(length(rows) > 1) {
        sqrt(colSums(xk^2) / (length(rows) - 1))
      } else {
        rep(0, ncol(x))
      }
      # Genes with no variation in this group (within rounding error) are set
      # to zero rather than scaled.
      is_constant <- !(apply(x[rows, , drop = FALSE], 2, function(v) 
        diff(range(v))) > 1e-8)
      scale[is_constant] <- 1
      xk <- sweep(xk, 2, scale, "/")
      xk[, is_constant] <- 0
      x[rows, ] <- xk
    }
    return(x)
  }
  
  # Group probabilities: model-based centering.
  W <- cbind(w, 1 - w)
  WtW <- crossprod(W)
  if(abs(det(WtW)) < 1e-10) {
    # The probabilities are the same for every sample, so the two group 
    # means cannot be separated; center each gene by its overall mean.
    return(sweep(x, 2, colMeans(x), "-"))
  }
  fitted <- W %*% solve(WtW, crossprod(W, x))
  x - fitted
}

#' Differential network analysis on a single pathway for a cluster worker
#' 
#' This is an internal function used by \code{\link{dnapath}} when running
#' in parallel on a cluster of R sessions (which is how parallel processing is
#' performed on Windows). It unpacks a task and calls 
#' \code{\link{dna_pathway}}.
#' 
#' @param task A list containing `x`, the gene expression data for the genes 
#' in the pathway; `pathway`, a vector of the gene names in the pathway; and
#' `pathway_genes`, the indices of the pathway's genes in the full dataset; 
#' `label`, a description of the pathway used in error messages; and 
#' (optionally) `seed`, a seed to set before analyzing the pathway.
#' @param ... Additional arguments are passed into \code{\link{dna_pathway}}.
#' @return A list containing the results of the differential network analysis
#' for a single pathway.
#' @keywords internal
dna_pathway_task <- function(task, ...) {
  if(!is.null(task$seed)) {
    set.seed(task$seed)
  }
  tryCatch(
    dna_pathway(task$x, task$pathway, ..., pathway_genes = task$pathway_genes, 
                subset_x = FALSE),
    error = function(e) {
      stop("The analysis failed for ", task$label, ": ", conditionMessage(e), 
           call. = FALSE)
    })
}

#' Print function for 'dnapath_list' object.
#' 
#' @param x A 'dnapath_list' object from \code{\link{dnapath}}.
#' @param ... Additional arguments are ignored.
#' @return Prints a summary of the module.
#' @export
print.dnapath_list <- function(x, ...) {
  if(!inherits(x, "dnapath_list")) 
    stop(paste0("'", deparse(substitute(x)), 
                "' is not a 'dnapath_list' object."))
  
  groups <- x$param$groups
  
  message <- paste0("Differential network analysis results between ", groups[1], 
                    " (group 1) and ", groups[2], " (group 2) over ", length(x), 
                    " out of ", x$param$n_pathways, " pathways analyzed.\n")
  cat(message)
  print(summary(x))
}

#' Print function for 'dnapath' object.
#' 
#' @param x A 'dnapath' object from \code{\link{dnapath}}.
#' @param ... Additional arguments are ignored.
#' @return Prints a summary of the module.
#' @export
print.dnapath <- function(x, ...) {
  if(!inherits(x, "dnapath")) 
    stop(paste0("'", deparse(substitute(x)), 
                "' is not a 'dnapath' object."))
  
  pathway <- drop(x$pathway$name)
  p <- length(x$pathway$genes)
  # Describe the genes analyzed, and the size of the pathway if it is larger
  # (some of its genes may not be in the expression data).
  size <- x$pathway$n_genes
  genes_text <- if(!is.null(size) && size > p) {
    paste0("containing ", p, " genes (of the ", size, 
           " genes in the pathway, ", size - p, " are not in the data).\n")
  } else {
    paste0("containing ", p, " genes.\n")
  }
  n_pathways <- x$param$n_pathways
  groups <- x$param$groups
  
  message <- paste0("Differential network analysis between ", groups[1], 
                    " (group 1) and ", groups[2], " (group 2).\n")
  
  if(is.null(pathway)) {
    message <- paste0(message, "Results for an unnamed ", "pathway", 
                      " (out of ", n_pathways, " pathways analyzed) ",
                      genes_text)
  } else {
    message <- paste0(message, 'Results for the pathway "', pathway, 
                      '" (out of ', n_pathways, " pathways analyzed) ",
                      genes_text)
  }
  
  # Add pathway p-value to the message. 
  p_value <- round(x$pathway$p_value_path, 3)
  if(is.na(p_value)) {
    p_value <- "is NA because the inferred group-specific networks are empty"
  } else if(p_value == 0) {
    p_value <- "< 0.001"
  } else {
    p_value <- paste("=", p_value)
  }
  
  message <- paste0(message, 'Pathway p-value ', p_value, ".")
  
  mean_expr <- get_mean_expr_mat(x)
  
  message <- paste0(message, " The mean expression of genes in the pathway is ",
                    round(mean(mean_expr[1, ]), 1), " in group 1 and ",
                    round(mean(mean_expr[2, ]), 1), " in group 2.\n")
  
  cat(message)
  if(!is.na(x$pathway$p_value_path))
    print(summary(x))
}


#' Summary function for 'dnapath_list' object.
#' 
#' @param object A 'dnapath_list' object from \code{\link{dnapath}}.
#' @param by_gene If TRUE, summarizes the differential network analysis by genes
#' instead of by pathways.
#' @param alpha_pathway Threshold for p-values of pathway DC scores; used 
#' to subset the results. If NULL (or 1), results for all pathways are shown.
#' @param alpha_gene Threshold for p-values of gene DC scores. Used to determine
#' the number of genes that are differentially connected within each pathway.
#' Defaults to 0.1 or the minimum possible threshold for the number
#' of permutations performed, whichever is greater.
#' @param monotonized If TRUE, monotonized p-values are used.
#' @param ... Additional arguments are ignored.
#' @return Summarizes the differential network analysis results.
#' @seealso 
#' \code{\link{summarize_pathways}}, \code{\link{summarize_genes}}
#' @export
#' @examples 
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' summary(results) # Summary across all pathways in the analysis.
summary.dnapath_list <- function(object, by_gene = FALSE, 
                             alpha_pathway = 1, alpha_gene = 0.1, 
                             monotonized = FALSE, ...) {
  if(is.null(alpha_gene)) {
    alpha_gene <- max(0.1, get_min_alpha(object))
  }
  if(alpha_gene < get_min_alpha(object)) {
    warning("alpha_gene = ", alpha_gene, " is too low given the number of ",
            "permutations. Setting to ", get_min_alpha(object))
    alpha_gene <- get_min_alpha(object)
  }
  
  if(is.null(alpha_pathway)) {
    alpha_pathway <- 1
  }
  if(alpha_pathway < get_min_alpha(object)) {
    warning("alpha_pathway = ", alpha_pathway, " is too low given the number of ",
            "permutations. Setting to ", get_min_alpha(object))
    alpha_pathway <- get_min_alpha(object)
  }
  
  if(by_gene) {
    df <- summarize_genes(object, 
                          alpha = alpha_gene,
                          monotonized = monotonized)
  } else {
    df <- summarize_pathways(object, 
                             alpha = alpha_pathway, 
                             alpha_gene = alpha_gene,
                             monotonized = monotonized)
  }
  
  return(df)
}

#' Summary function for 'dnapath' object.
#' 
#' @param object A 'dnapath' object from \code{\link{dnapath}}.
#' @param by_gene If TRUE, summarizes the differential network analysis by genes;
#' otherwise, summarizes by gene-gene interactions.
#' @param alpha Threshold for p-values to determine significance; defaults 
#' to 1 and returns all results. If 'by_gene'
#' is FALSE, then 'alpha' is used to filter edges. If 'by_gene' is TRUE,
#' then 'alpha' is used to filter genes. 
#' @param monotonized If TRUE, monotonized p-values are used.
#' @param ... Additional arguments are ignored.
#' @return Summarizes the differential network analysis result.
#' @seealso 
#' \code{\link{summarize_genes}}, \code{\link{summarize_edges}}
#' @export
#' @examples
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' summary(results[[1]]) # Summary of the first pathway in the results.
summary.dnapath <- function(object, by_gene = TRUE, alpha = 1, 
                            monotonized = FALSE, ...) {
  if(is.null(alpha)) {
    alpha <- 1
  }
  if(alpha < get_min_alpha(object)) {
    warning("alpha = ", alpha, " is too low given the number of ",
            "permutations. Setting to ", get_min_alpha(object))
    alpha <- get_min_alpha(object)
  }
  
  if(by_gene) {
    df <- summarize_genes_for_pathway(object, 
                                      alpha = alpha,
                                      monotonized = monotonized)
  } else {
    df <- summarize_edges(object, 
                          alpha = alpha,
                          monotonized = monotonized)
  }
  
  df <- df[order(df$p_value, -df$dc_score), ]
  
  return(df)
}


#' Subset function for 'dnapath_list' object.
#' 
#' @param x A 'dnapath_list' object from \code{\link{dnapath}}.
#' @param pathways A set of pathways to index on. This can be (1) a vector of 
#' character strings, corresponding to 
#' pathway names or regular expressions used to find pathways, (2) a vector of 
#' indices to select pathways, (3) a vector of 
#' negative indices indicating pathways to remove, or (4) a logical (boolean) 
#' vector  that is the same length of current number of pathways in `x`.
#' @param genes A set of gene names to index on; exact matching is used. Only 
#' pathways containing these genes are retained. 
#' @param ... Additional arguments are ignored.
#' @return A subset of the differential network analysis results.
#' @export
#' @examples
#' data(psoriasis)
#' data(psoriasis_pathways)
#' # Run the differential network analysis.
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10, seed = 0)
#' summary(results) # Summary over all pathways in the pathway list.
#' 
#' # Subset on pathways that contain "interleukin" in their name.
#' interleukin_pathways <- subset(results, pathways = "interleukin")
#' summary(interleukin_pathways)
#' # Subset on pathways that contain the gene STAT3 (Entrez gene ID 6774).
#' pathways_with_stat3 <- subset(results, genes = "6774")
#' summary(pathways_with_stat3)
#' 
#' # Multiple pathways and/or genes can also be specified. 
#' # Specifying both acts as an "OR" operation. For example, the following 
#' # subset contains the pathways with "interferon" or "TNF" in their names 
#' # OR the pathways that contain the gene STAT3.
#' results_OR <- subset(results, 
#'                      pathways = c("interferon", "TNF"),
#'                      genes = "6774")
#' summary(results_OR)
#' # To subset on pathways that have both a specific pathway name AND
#' # certain genes, call the subset function twice: once specifying the
#' # `pathways` argument, then pass those results back into subset() with the
#' # `genes` argument specified. For example:
#' results_AND <- subset(results, pathways = "interleukin")
#' results_AND <- subset(results_AND, genes = "6774")
#' summary(results_AND)
subset.dnapath_list <- function(x, pathways = NULL, genes = NULL, ...) {
  # Pathways to keep or remove. These are used so that both pathways and genes
  # can be provided, and the union of results is returned.
  index_keep <- rep(FALSE, length(x$pathway))
  index_remove <- rep(FALSE, length(x$pathway)) # Only used for -pathway input.
  
  if(!is.null(pathways)) {
    if(is.numeric(pathways)) {
      if(all(pathways > 0)) {
        index_keep[pathways] <- TRUE
      } else if(all(pathways < 0)) {
        index_remove[-pathways] <- TRUE
      } else {
        stop("pathway indices must be all positive or all negative.")
      }
    } else if(is.logical(pathways)) {
      if(length(pathways) == length(x)) {
        index_keep[pathways] <- TRUE
      } else {
        stop("pathway is a logical vector but is not same length as the current",
             "number of pathways in 'x'.")
      }
    } else if(is.character(pathways)) {
      for(pathway in pathways) {
        # Match the text literally (ignoring case), and also as a regular 
        # expression if it is a valid one. Pathway names often contain 
        # characters such as parentheses that have a special meaning in 
        # regular expressions.
        is_match <- grepl(tolower(pathway), tolower(names(x)), fixed = TRUE)
        is_regex_match <- tryCatch(
          suppressWarnings(grepl(pathway, names(x), ignore.case = TRUE)),
          error = function(e) rep(FALSE, length(is_match)))
        index <- which(is_match | is_regex_match)
        if(length(index) > 0)
          index_keep[index] <- TRUE
      }
    }
  }
  
  gene_names <- x$param$gene_names
  
  if(!is.null(genes)) {
    for(gene in genes) {
      index <- which(vapply(x$pathway, function(path) 
        any(gene_names[path$genes] == gene), logical(1)))
      if(length(index) > 0)
         index_keep[index] <- TRUE
    }
  }
  
  # If pathways were specified for removal, update index_keep.
  if(sum(index_remove) > 0) {
    if(!is.null(genes)) {
      # If pathways were subset on genes, then update the index_keep array.
      index_keep[index_remove] <- FALSE
    } else {
      # Otherwise, keep all pathways that were not specified for removal.
      index_keep[!index_remove] <- TRUE
    }
  }
  
  x <- x[index_keep]
  return(x)
}


#' Sort function for 'dnapath_list' object.
#' 
#' @param x A 'dnapath_list' object from \code{\link{dnapath}}.
#' @param decreasing Logical. If TRUE, results are sorted in decreasing order. 
#' If NULL (the default), the results are sorted in decreasing order unless
#' sorting by "p_value" (the most significant pathways are placed first) or 
#' by "pathway" (the names are placed in alphabetical order).
#' @param by The variable to sort the results by. Must be one of: "mean_expr", 
#' the mean expression of each pathway across both groups; "mean_expr1"
#' or "mean_expr2", the mean expression of each pathway in group
#' 1 or 2, respectively; "dc_score", the differential connectivity score
#' of the pathway; "p_value", the p-value of the dc score; "n_genes", 
#' the number of genes in each pathway; "pathway", the pathway names; or 
#' "n_dc" the number of significantly differentially connected genes in each 
#' pathway (using a threshold of 0.1 for the gene p-values, as in the summary
#' table).
#' @param ... Additional arguments are ignored.
#' @return The differential network analysis results ordered by DC pathway score.
#' @export
#' @examples
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' # Filter out pathways that have p-values above 0.2.
#' results_sig <- filter_pathways(results, 0.2) 
#' sort(results_sig, by = "dc_score") # Sort by the pathway DC score.
#' sort(results_sig, by = "n_genes") # Sort by the pathway size.
#' sort(results_sig, by = "mean_expr") # Sort by the mean expression.
sort.dnapath_list <- function(x, decreasing = NULL, by = "dc_score", ...) {
  if(!inherits(x, "dnapath_list"))
    stop(deparse(substitute(x)), " is not a 'dnapath_list' object.")
  
  by <- tolower(by[1])
  
  # If there are no pathways, there is nothing to sort.
  if(length(x) == 0) {
    return(x)
  }
  
  if(is.null(decreasing)) {
    # Largest values first, except for p-values (most significant first) and
    # pathway names (alphabetical order).
    decreasing <- !(by %in% c("p_value", "pathway"))
  }
  
  if(by == "mean_expr") {
    mean_expr <- get_mean_expr_mat(x)
    index <- order(sapply(x$pathway, function(path) mean(mean_expr[, path$genes])), 
                   decreasing = decreasing)
  } else if(by == "mean_expr1") {
    mean_expr <- get_mean_expr_mat(x)
    index <- order(sapply(x$pathway, function(path) mean(mean_expr[1, path$genes])), 
                   decreasing = decreasing)
  } else if(by == "mean_expr2") {
    mean_expr <- get_mean_expr_mat(x)
    index <- order(sapply(x$pathway, function(path) mean(mean_expr[2, path$genes])), 
                   decreasing = decreasing)
  } else if(by == "dc_score") {
    index <- order(sapply(x$pathway, function(path) path$d_pathway), 
                   decreasing = decreasing)
  } else if(by == "p_value") {
    index <- order(sapply(x$pathway, function(path) path$p_value_path), 
                   decreasing = decreasing)
  } else if(by == "n_genes") {
    index <- order(sapply(x$pathway, function(path) length(path$genes)), 
                   decreasing = decreasing)
  } else if(by == "pathway") {
    pathway_names <- sapply(x$pathway, function(path) {
      if(is.null(path$name)) NA_character_ else path$name
    })
    index <- order(pathway_names, decreasing = decreasing)
  } else if(by == "n_dc") {
    # Use the same threshold as the `n_dc` column in the summary table.
    alpha <- max(0.1, get_min_alpha(x))
    index <- order(sapply(x$pathway, function(path) {
      sum(path$p_value_genes <= alpha, na.rm = TRUE)
    }), decreasing = decreasing)
  } else {
    stop('`by` must be one of: "mean_expr", the mean expression of ',
         'each pathway across both groups; "mean_expr1" or "mean_expr2", the ',
         'mean expression of each pathway in group 1 or 2, respectively; ',
         '"dc_score", the differential connectivity score of the pathway; ',
         '"p_value", the p-value of the dc score; "n_genes", the number of ',
         'genes in each pathway; "pathway", the pathway name; ', 
         'or "n_dc" the number of significantly ', 
         'differentially connected genes in each pathway.')
  }

  x <- x[index]
  
  return(x)
}


#' Extract parts of a 'dnapath_list' object.
#' 
#' @param x A 'dnapath_list' object from \code{\link{dnapath}}.
#' @param i The indices of pathways to extract.
#' @param ... Additional arguments are ignored.
#' @return A 'dnapath_list' object containing pathways indexed by 'i'.
#' @export
`[.dnapath_list` <- function(x, i, ...) {
  x$pathway <- x$pathway[i]
  # If all pathways are removed, return the empty list.
  if(length(x$pathway) == 0) {
    return(x)
  }
  
  p <- length(x$param$gene_names)
  remove_genes <- rep(TRUE, p)
  # x$pathway[[j]]$genes contains indices for x$param$gene_names that 
  # correspond to the genes contained in the pathway.
  # First, obtain all indices that are retained in the subset.
  keep <- sort(unique(unlist(lapply(x$pathway, function(x) x$genes))))
  # Check that the selected pathways are not empty.
  if(length(keep) == 0) {
    warning("Selected pathways contained no genes. Returning NULL.")
    return(NULL)
  }
  # Do not remove the gene names that are indexed by the pathways.
  remove_genes[keep] <- FALSE
  # New indices are shifted by the number of genes that were removed
  # before them. For ex. if the first first 3 genes are removed,
  # index 4 will become 4 - 3. If gene 5 is also removed. Index 6
  # would become 6 - (3 + 1) = 2.
  # The cumsum counts the number of genes that were removed prior
  # to each index.
  index_shift <- cumsum(remove_genes)
  # In the above example, newindex would be the vector 
  # (0, 0, 0, 1, 0, 2, ...). 
  # Indices 4 and 5 are retained and newindex[(4, 5)] provides the
  # new, shifted indices.
  newindex <- ((1:p) - index_shift)
  
  # Loop through each pathway and store the new gene indices.
  for(j in 1:length(x)) {
    x$pathway[[j]]$genes <- newindex[x$pathway[[j]]$genes]
  }
  
  # Update the gene names, counts, and x data set.
  x$param$gene_names <- x$param$gene_names[!remove_genes]
  x$param$n_pathways_containing_gene <- x$param$n_pathways_containing_gene[!remove_genes]
  x$param$x <- x$param$x[, !remove_genes, drop = FALSE]
  
  return(x)
}
 
#' Extract results of a single pathway from a 'dnapath' object.
#' 
#' @param x A 'dnapath' object.
#' @param i The index specifying which pathway to extract.
#' @param ... Additional arguments are ignored.
#' @return The 'dnapath' object unmodified
#' @note In the current implementation, there is nothing to subset on for
#' individual pathway results, so the original object is returned unmodified.
#' @export
#' @examples
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways[[1]],
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' results[1]
`[.dnapath` <- function(x, i, ...) {
  return(x)
}


#' Extract results of a single pathway from a 'dnapath_list' object.
#' 
#' @param x A 'dnapath_list' object from \code{\link{dnapath}}.
#' @param i The index specifying which pathway to extract.
#' @param ... Additional arguments are ignored.
#' @return A 'dnapath' object containing a single pathway result.
#' @export
#' @examples
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' results[[1]]
`[[.dnapath_list` <- function(x, i, ...) {
  if(length(i) != 1) {
    stop("The index should have length equal to 1.")
  }
  x$pathway <- x$pathway[[i]]
  class(x) <- "dnapath"
  return(x)
}

#' Extract results of a single pathway from a 'dnapath' object.
#' 
#' @param x A 'dnapath' object.
#' @param i The index specifying which pathway to extract.
#' @param ... Additional arguments are ignored.
#' @return The 'dnapath' object unmodified
#' @note In the current implementation, there is nothing to subset on for
#' individual pathway results, so the original object is returned unmodified.
#' @export
#' @examples
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways[[1]],
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' results[[1]]
`[[.dnapath` <- function(x, i, ...) {
  return(x)
}



#' Replace parts of a 'dnapath_list' object.
#' 
#' This functionality is not implemented and will return an error.
#' 
#' @param x A 'dnapath_list' object from \code{\link{dnapath}}.
#' @param ... Additional arguments are ignored.
#' @param value A 'dnapath_list' object.
#' @return Replacement is not defined; an error is generated.
#' @export
`[<-.dnapath_list` <- function(x, ..., value) {
  stop("Replacement undefined for 'dnapath_list' object.")
}

#' Replace parts of a 'dnapath' object.
#' 
#' This functionality is not implemented and will return an error.
#' 
#' @param x A 'dnapath' object from \code{\link{dnapath}}.
#' @param ... Additional arguments are ignored.
#' @param value A 'dnapath' object.
#' @return Replacement is not defined; an error is generated.
#' @export
`[<-.dnapath` <- function(x, ..., value) {
  stop("Replacement undefined for 'dnapath' object.")
}




#' Combine two 'dnapath_list' objects.
#' 
#' This functionality is not implemented and will return an error.
#' 
#' @param ... 'dnapath_list' objects to be concatenated.
#' @return Concatenation is not defined; an error is generated.
#' @export
`c.dnapath_list` <- function(...) {
  stop("Concatenation is undefined for 'dnapath_list' objects.")
}

#' Combine two 'dnapath' objects.
#' 
#' This functionality is not implemented and will return an error.
#' 
#' @param ... 'dnapath' objects to be concatenated.
#' @return Concatenation is not defined; an error is generated.
#' @export
`c.dnapath` <- function(...) {
  stop("Concatenation is undefined for 'dnapath' objects.")
}






#' Reverse the order of pathways in a 'dnapath_list' object.
#' 
#' @param x A 'dnapath_list' object from \code{\link{dnapath}}.
#' @param ... Additional arguments are ignored.
#' @return A 'dnapath_list' object containing the pathways in 'x' in reverse order.
#' @export
#' @examples
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' # Filter out pathways that have p-values above 0.2.
#' results <- filter_pathways(results, 0.2) 
#' results <- sort(results, by = "dc_score") # Sort by the pathway DC score.
#' results <- rev(results) # Reverse the ordering.
rev.dnapath_list <- function(x, ...) {
  return(x[rev(seq_len(length(x)))])
}






#' The pathway names in a 'dnapath_list' object.
#' 
#' @param x A 'dnapath_list' object from \code{\link{dnapath}}.
#' @return The pathway names.
#' @export
#' @examples
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' names(results)
names.dnapath_list <- function(x) {
  pathway_names <- unname(sapply(x$pathway, function(path) path$name))
  return(pathway_names)
}

#' The pathway names in a 'dnapath' object.
#' 
#' @param x A 'dnapath' object from \code{\link{dnapath}} or from subsetting
#' a 'dnapath_list'.
#' @return The pathway's name.
#' @export
#' @examples
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' names(results[[1]])
names.dnapath <- function(x) {
  pathway <- unname(x$pathway$name)
  return(pathway)
}





#' The number of pathways in a 'dnapath_list' object.
#' 
#' @param x A 'dnapath_list' object from \code{\link{dnapath}}.
#' @return The number of pathways.
#' @export
#' @examples
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' length(results)
length.dnapath_list <- function(x) {
  return(length(x$pathway))
}





#' Return the first part of the dnapath results.
#' 
#' @param x A 'dnapath_list' object.
#' @param ... Additional parameters are passed into 
#' \code{\link{summary.dnapath_list}}.
#' @return Returns the first five rows of the summary table of the
#' 'dnapath_list' object.
#' @export
#' @examples
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' head(results)
head.dnapath_list <- function(x, ...) {
  tab <- summary(x, ...)
  if(nrow(tab) <= 5) {
    return(tab)
  } else {
    return(tab[1:5, ])
  }
}

#' Return the last part of the dnapath results.
#' 
#' @param x A 'dnapath_list' object.
#' @param ... Additional parameters are passed into 
#' \code{\link{summary.dnapath_list}}.
#' @return Returns the last five rows of the summary table of the
#' 'dnapath_list' object.
#' @export
#' @examples
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' tail(results)
tail.dnapath_list <- function(x, ...) {
  tab <- summary(x, ...)
  if(nrow(tab) > 5) {
    return(tab[(nrow(tab) - 4):nrow(tab), ])
  } else {
    return(tab)
  }
}





#' Get mean expression of pathway genes in both groups
#'
#' @param x A 'dnapath' or 'dnapath_list' object.
#' @return A matrix of two rows whose columns contain the mean expression of 
#' each gene in the pathway.
#' @keywords internal
get_mean_expr_mat <- function(x) {
  # The expression data for the genes in `x`.
  expr <- x$param$x[, match(get_genes(x), colnames(x$param$x)), drop = FALSE]
  
  if(length(x$param$n) == 1) {
    # If sample sizes for each group aren't available, use weighted mean.
    group_prob <- x$param$group_prob
    mean_expr <- rbind(colSums(expr * group_prob[, 1]) / sum(group_prob[, 1]),
                       colSums(expr * group_prob[, 2]) / sum(group_prob[, 2]))
  } else {
    # The first n[1] rows are the samples from group 1.
    index_group_1 <- seq_len(x$param$n[1])
    mean_expr <- rbind(colMeans(expr[index_group_1, , drop = FALSE]),
                       colMeans(expr[-index_group_1, , drop = FALSE]))
  }
  
  return(mean_expr)
}
