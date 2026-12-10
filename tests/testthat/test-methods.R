data(meso)
data(p53_pathways)
results <- dnapath(meso$gene_expression, p53_pathways, meso$groups, 
                   n_perm = 30, seed = 1, early_stop = FALSE)

test_that("subset works for each type of index", {
  n <- length(results)
  expect_equal(names(subset(results, pathways = c(1, 3))), names(results)[c(1, 3)])
  
  # Negative indices remove pathways.
  expect_equal(names(subset(results, pathways = -1)), names(results)[-1])
  expect_equal(names(subset(results, pathways = -(1:2))), names(results)[-(1:2)])
  expect_error(subset(results, pathways = c(-1, 2)), "all positive or all negative")
  
  # Logical index.
  keep <- rep(c(TRUE, FALSE), length.out = n)
  expect_equal(names(subset(results, pathways = keep)), names(results)[keep])
  expect_error(subset(results, pathways = c(TRUE, FALSE)), "logical vector")
  
  # Pathway names (or parts of names).
  by_name <- subset(results, pathways = names(results)[2])
  expect_true(names(results)[2] %in% names(by_name))
  by_pattern <- subset(results, pathways = "p53")
  expect_true(all(grepl("p53", names(by_pattern), ignore.case = TRUE)))
  expect_equal(length(by_pattern), sum(grepl("p53", names(results), ignore.case = TRUE)))
  
  # Genes: keep the pathways that contain the gene.
  gene <- get_genes(results[[2]])[1]
  by_gene <- subset(results, genes = gene)
  contains_gene <- sapply(seq_len(n), function(i) gene %in% get_genes(results[[i]]))
  expect_equal(names(by_gene), names(results)[contains_gene])
  
  # Gene names are preserved after subsetting.
  expect_equal(get_genes(subset(results, pathways = 3)[[1]]), get_genes(results[[3]]))
})

test_that("sort works for each option", {
  values <- function(x, name) sapply(x$pathway, function(path) path[[name]])
  
  expect_false(is.unsorted(rev(values(sort(results), "d_pathway"))))
  expect_false(is.unsorted(values(sort(results, decreasing = FALSE), "d_pathway")))
  # The most significant pathways are first when sorting by p-value.
  expect_false(is.unsorted(values(sort(results, by = "p_value"), "p_value_path")))
  expect_false(is.unsorted(rev(values(sort(results, by = "p_value", decreasing = TRUE), 
                                      "p_value_path"))))
  # Pathway names are sorted alphabetically.
  expect_equal(names(sort(results, by = "pathway")), sort(names(results)))
  expect_equal(names(sort(results, by = "pathway", decreasing = TRUE)), 
               sort(names(results), decreasing = TRUE))
  
  n_genes <- sapply(sort(results, by = "n_genes")$pathway, 
                    function(path) length(path$genes))
  expect_false(is.unsorted(rev(n_genes)))
  
  for(by in c("mean_expr", "mean_expr1", "mean_expr2", "n_dc")) {
    sorted <- sort(results, by = by)
    expect_s3_class(sorted, "dnapath_list")
    expect_setequal(names(sorted), names(results))
  }
  expect_error(sort(results, by = "nothing"), "must be one of")
  
  expect_equal(names(rev(results)), rev(names(results)))
})

test_that("pathways can be filtered by p-value", {
  p_values <- sapply(results$pathway, function(path) path$p_value_path)
  filtered <- filter_pathways(results, alpha_pathway = 0.5)
  expect_equal(length(filtered), sum(p_values <= 0.5))
  expect_true(all(sapply(filtered$pathway, function(path) path$p_value_path) <= 0.5))
  expect_warning(filter_pathways(results, alpha_pathway = 0.001), "too low")
  
  expect_lte(nrow(head(results)), 5)
  expect_lte(nrow(tail(results)), 5)
  expect_output(print(results), "Differential network analysis results")
})

test_that("edge summaries are aligned with the genes", {
  x <- results[[1]]
  genes <- get_genes(x)
  p <- length(genes)
  nw <- get_networks(x)
  expect_equal(colnames(nw[[1]]), genes)
  expect_equal(nw[[1]], t(nw[[1]]), ignore_attr = TRUE)
  
  # Each row of the summary should match the entries of the two networks.
  tab <- summarize_edges(x, alpha = 1)
  expect_equal(nrow(tab), p * (p - 1) / 2)
  pairs <- strsplit(tab$edges, " - ")
  gene_a <- match(sapply(pairs, function(pair) pair[1]), genes)
  gene_b <- match(sapply(pairs, function(pair) pair[2]), genes)
  expect_equal(tab$nw1, nw[[1]][cbind(gene_a, gene_b)])
  expect_equal(tab$nw2, nw[[2]][cbind(gene_a, gene_b)])
  expect_equal(tab$dc_score, abs(tab$nw1 - tab$nw2))
  
  # With require_dc_genes, an edge is kept only if its own p-value and the 
  # smaller of its two genes' p-values are both below alpha.
  alpha <- 0.2
  p_genes <- x$pathway$p_value_genes
  is_dc <- (tab$p_value <= alpha) & (pmin(p_genes[gene_a], p_genes[gene_b]) <= alpha)
  for(monotonized in c(FALSE, TRUE)) {
    if(monotonized) {
      p_genes <- x$pathway$p_value_genes_mono
      tab <- summarize_edges(x, alpha = 1, monotonized = TRUE)
      is_dc <- (tab$p_value <= alpha) & 
        (pmin(p_genes[gene_a], p_genes[gene_b]) <= alpha)
    }
    tab_dc <- summarize_edges(x, alpha = alpha, require_dc_genes = TRUE,
                              monotonized = monotonized)
    expect_equal(tab_dc$edges, tab$edges[is_dc])
    # Requiring DC genes can only remove edges.
    expect_lte(nrow(tab_dc), nrow(summarize_edges(x, alpha = alpha, 
                                                  monotonized = monotonized)))
  }
  expect_true(any(is_dc) || nrow(tab_dc) == 0)
  
  expect_error(summarize_edges(results), "not available for `dnapath_list`")
})

test_that("the minimum alpha accounts for early stopping", {
  expect_equal(get_min_alpha(results), 1 / 31)
  expect_equal(get_min_alpha(results[[1]]), 1 / 31)
  expect_true(is.na(get_min_alpha("not a dnapath object")))
  
  stopped <- dnapath(meso$gene_expression, p53_pathways, meso$groups, 
                     n_perm = 100, seed = 1, n_exceed = 5)
  n_used <- unname(sapply(stopped$pathway, function(path) path$n_perm))
  i <- which.min(n_used)
  expect_lt(n_used[i], 100)
  expect_equal(get_min_alpha(stopped), 1 / 101)
  expect_equal(get_min_alpha(stopped[[i]]), 1 / (n_used[i] + 1))
  expect_true(all(stopped[[i]]$pathway$p_value_genes >= 1 / (n_used[i] + 1)))
})

test_that("plots can be created", {
  skip_if_not_installed("igraph")
  pdf(NULL)
  on.exit(dev.off())
  
  g <- plot(results[[1]])
  expect_s3_class(g, "dnapath_network_plot")
  expect_no_error(plot(results[[1]], alpha = 0.2, only_dc = TRUE))
  expect_no_error(plot(results[[1]], alpha = 0.2, require_dc_genes = TRUE, 
                       monotonized = TRUE))
  
  nw <- get_networks(results[[1]])
  g <- plot_network(nw[[1]])
  expect_s3_class(g, "dnapath_network_plot")
  expect_no_error(plot_network(nw[[2]], compare_graph = g))
  expect_no_error(plot(results[[1]], compare_graph = g))
  expect_error(plot_network(nw[[1]][, -1]), "square matrix")
  
  skip_if_not_installed("ggplot2")
  genes <- get_genes(results)[1:2]
  expect_s3_class(plot_pair(results, genes[1], genes[2]), "ggplot")
  expect_s3_class(plot_pair(results[[1]], genes[1], genes[2], method = NULL, 
                            use_facet = TRUE), "ggplot")
})

test_that("genes can be renamed", {
  gene_mat <- data.frame(old = c("a", "b", "c"), new = c("A", "B", "C"),
                         stringsAsFactors = TRUE)
  expect_equal(rename_genes(c("b", "z", "a"), gene_mat), c("B", "z", "A"))
  expect_equal(rename_genes(list(p1 = c("a", "b"), p2 = c("c", "z")), gene_mat),
               list(p1 = c("A", "B"), p2 = c("C", "z")))
  expect_equal(rename_genes(c("a", "b"), c("a", "A")), c("A", "b"))
  
  # If a gene has more than one new name, the first is used with a warning.
  gene_mat_dup <- rbind(gene_mat, data.frame(old = "a", new = "A2"))
  expect_warning(renamed <- rename_genes(c("a", "b"), gene_mat_dup), 
                 "Duplicate names found for a")
  expect_equal(renamed, c("A", "B"))
  expect_no_warning(rename_genes(c("b", "c"), gene_mat_dup))
  
  expect_error(rename_genes(c("a", "b")), "cannot all be NULL")
  expect_error(rename_genes(c("a", "b"), cbind(1:2, 1:2, 1:2)), "2 column matrix")
  
  # Renaming the genes in a set of results.
  genes <- get_genes(results)
  gene_mat <- cbind(genes, paste0("gene_", genes))
  renamed <- rename_genes(results, gene_mat)
  expect_equal(get_genes(renamed), paste0("gene_", genes))
  expect_equal(colnames(renamed$param$x), paste0("gene_", genes))
  expect_equal(get_genes(renamed[[2]]), paste0("gene_", get_genes(results[[2]])))
  expect_true(all(grepl("^gene_", summarize_edges(renamed[[1]], alpha = 1)$edges)))
})

test_that("entrezgene IDs and symbols can be mapped offline", {
  # Without the biomaRt package, the mapping archived in this package is used.
  skip_if(requireNamespace("biomaRt", quietly = TRUE))
  mapping <- suppressMessages(entrez_to_symbol(c(7157, 999999999), "human"))
  expect_equal(mapping$hgnc_symbol, c("TP53", "999999999"))
  mapping <- suppressMessages(symbol_to_entrez(c("TP53", "not a gene"), "human"))
  expect_equal(mapping$entrezgene_id, c(7157, -1))
  # No archived mapping is available for other species.
  mapping <- suppressMessages(entrez_to_symbol(c(7157, 1026), "mouse"))
  expect_equal(mapping[, 2], c("NA", "NA"))
  mapping <- suppressMessages(symbol_to_entrez("Trp53", "mouse"))
  expect_equal(mapping$entrezgene_id, -2)
})

test_that("sorting by n_dc matches the summary table", {
  sorted <- sort(results, by = "n_dc")
  n_dc <- summary(sorted)[[5]]
  expect_false(is.unsorted(rev(n_dc)))
})

test_that("pathway names with special characters can be used in subset", {
  renamed <- results
  renamed$pathway[[1]]$name <- "Signalling (part 1"
  renamed$pathway[[2]]$name <- "Signalling [part 2] (See also: other)"
  expect_equal(names(subset(renamed, pathways = "Signalling (part 1")), 
               "Signalling (part 1")
  expect_equal(names(subset(renamed, pathways = "[part 2] (see also")), 
               "Signalling [part 2] (See also: other)")
  # Regular expressions still work.
  expect_length(subset(renamed, pathways = "^Signalling"), 2)
  expect_length(subset(renamed, pathways = "no such pathway"), 0)
})

test_that("an empty set of pathways can be used", {
  p_min <- min(sapply(results$pathway, function(path) path$p_value_path))
  skip_if(p_min <= 1 / 31)
  none <- filter_pathways(results, alpha_pathway = 1 / 31)
  expect_s3_class(none, "dnapath_list")
  expect_length(none, 0)
  expect_equal(nrow(summary(none)), 0)
  expect_equal(nrow(summarize_genes(none)), 0)
  expect_output(print(none), "over 0 out of 13 pathways")
  expect_length(sort(none, by = "p_value"), 0)
  expect_length(rev(none), 0)
  expect_equal(nrow(head(none)), 0)
  expect_length(subset(none, genes = "7157"), 0)
  expect_length(subset(none, pathways = "p53"), 0)
})

test_that("mean expression is computed with a single sample in a group", {
  set.seed(50)
  x <- matrix(rexp(7 * 4), nrow = 7, dimnames = list(NULL, paste0("g", 1:4)))
  results <- dnapath(x, colnames(x), c("a", rep("b", 6)), 
                     network_inference = run_corr, n_perm = 3)
  mean_expr <- dnapath:::get_mean_expr_mat(results)
  expect_equal(unname(mean_expr[1, ]), unname(x[1, ]))
  expect_equal(unname(mean_expr[2, ]), unname(colMeans(x[-1, ])))
  expect_s3_class(summary(results), "tbl")
})
