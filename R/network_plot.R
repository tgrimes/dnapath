#' Plot an association network
#'
#' Plots a network from a symmetric adjacency or association matrix, using
#' \code{igraph} for the underlying graph layout and rendering. This function
#' is used internally by \code{\link{plot.dnapath}}, and is exported for use
#' when plotting the networks returned by \code{\link{get_networks}}.
#' The implementation is adapted from the \code{plot_network} function in the
#' \code{SeqNet} package \insertCite{seqnet}{dnapath}.
#' @param network A symmetric matrix. If the off-diagonal, lower-triangular
#' values only take values of 0 and 1 (e.g. a logical matrix), the matrix is
#' treated as an unweighted adjacency matrix. Otherwise, the nonzero values
#' are treated as edge weights (association scores).
#' @param compare_graph (Optional) a 'dnapath_network_plot' object, as
#' returned by this function, used to keep the node layout consistent when
#' plotting multiple networks that share nodes.
#' @param as_subgraph If TRUE, nodes without any edges are removed before
#' plotting.
#' @param node_scale (Optional) multiplier for node sizes.
#' @param edge_scale (Optional) multiplier for edge widths.
#' @param node_color (Optional) color used for the nodes.
#' @param generate_layout An \code{igraph} layout-generating function (see
#' \code{\link[igraph]{layout_}}), used to set the node coordinates when
#' \code{compare_graph} is not provided.
#' @param include_vertex_labels If TRUE, node labels are displayed.
#' @param display_plot If TRUE, the network is plotted.
#' @param ... Additional arguments are passed into the \code{igraph} plotting
#' function, \code{\link[igraph]{plot.igraph}}.
#' @return A 'dnapath_network_plot' object (invisibly). This can be plotted
#' again via \code{plot()}, or used as the \code{compare_graph} argument in a
#' subsequent call to \code{plot_network} to keep the same node layout.
#' @references
#' \insertRef{seqnet}{dnapath}
#' @export
#' @examplesIf requireNamespace("igraph", quietly = TRUE)
#' data(psoriasis)
#' data(psoriasis_pathways)
#' set.seed(0)
#' results <- dnapath(x = psoriasis$expression, pathway_list = psoriasis_pathways,
#'                    group_labels = psoriasis$groups, n_perm = 10)
#' nw <- get_networks(results[[1]])
#' # Plot the two networks (in separate plots), using the same node layout.
#' g <- plot_network(nw[[1]])
#' plot_network(nw[[1]], compare_graph = g)
plot_network <- function(network, compare_graph = NULL, as_subgraph = FALSE,
                         node_scale = 4, edge_scale = 1,
                         node_color = adjustcolor("orange", 0.5),
                         generate_layout = igraph::nicely,
                         include_vertex_labels = TRUE,
                         display_plot = TRUE, ...) {
  check_igraph()
  if(!is.matrix(network)) {
    stop("Argument 'network' must be a matrix.")
  }
  if(nrow(network) != ncol(network)) {
    stop("Argument 'network' must be a square matrix.")
  }
  if(!all(network == t(network))) {
    stop("Argument 'network' must be a symmetric matrix.")
  }
  if(is.null(colnames(network))) {
    colnames(network) <- 1:ncol(network)
  }
  rownames(network) <- colnames(network) # Ensure dimnames are symmetric too.
  if(!is.null(compare_graph)) {
    if(!inherits(compare_graph, "dnapath_network_plot"))
      stop("Argument 'compare_graph' must be a 'dnapath_network_plot' object.")
    if((nrow(compare_graph$coords) != ncol(network)) &&
       !all(attr(igraph::V(compare_graph$graph), "names") %in% colnames(network)))
      stop(paste("Argument 'compare_graph' and 'network' must contain the same",
                 "number of nodes or contain an overlapping set of nodes."))
  }
  if(node_scale <= 0) stop("Argument 'node_scale' must be positive.")
  if(edge_scale <= 0) stop("Argument 'edge_scale' must be positive.")

  diag(network) <- 0
  network[abs(network) < 10^-13] <- 0
  is_weighted <- any(!(network[lower.tri(network)] %in% c(0, 1)))

  if(is_weighted) {
    assoc_matrix <- abs(network)
    adj_matrix <- 1 * (assoc_matrix != 0)
    g <- igraph::graph_from_adjacency_matrix(assoc_matrix, mode = "undirected",
                                             weighted = TRUE)
  } else {
    adj_matrix <- 1 * (network != 0)
    assoc_matrix <- NULL
    g <- igraph::graph_from_adjacency_matrix(adj_matrix, mode = "undirected",
                                             weighted = NULL)
  }

  if(is.null(compare_graph)) {
    g_compare <- NULL
  } else {
    g_compare <- compare_graph$graph
    common_nodes <- intersect(attr(igraph::V(g), "names"),
                              attr(igraph::V(g_compare), "names"))
    index_subset_g <- which(attr(igraph::V(g), "names") %in% common_nodes)
    index_subset_g_compare <- which(attr(igraph::V(g_compare), "names") %in% common_nodes)
    g <- igraph::induced_subgraph(g, index_subset_g)
    if(!is.null(assoc_matrix)) {
      assoc_matrix <- assoc_matrix[index_subset_g, index_subset_g]
    }
    adj_matrix <- adj_matrix[index_subset_g, index_subset_g]
  }

  if(as_subgraph) {
    index_nodes <- unname(which(igraph::degree(g) > 0))
    if(length(index_nodes) == 0) {
      warning("Cannot create subgraph; the network must contain at least one edge.")
    } else {
      if(!is.null(g_compare)) {
        index_subset_g_compare <- index_subset_g_compare[index_nodes]
      }
      g <- igraph::induced_subgraph(g, index_nodes)
      if(!is.null(assoc_matrix)) {
        assoc_matrix <- assoc_matrix[index_nodes, index_nodes]
      }
      adj_matrix <- adj_matrix[index_nodes, index_nodes]
    }
  }

  if(is.null(compare_graph)) {
    coords <- igraph::layout_(g, generate_layout())
  } else {
    coords <- compare_graph$coords[index_subset_g_compare, ]
  }
  if(nrow(coords) != igraph::vcount(g)) {
    stop("coords do not match number of vertices in the graph.")
  }

  if(!is.null(assoc_matrix)) {
    max_assoc <- max(assoc_matrix[lower.tri(assoc_matrix)])
    node_weights <- sqrt(colSums(assoc_matrix) / ifelse(max_assoc == 0, 1, max_assoc))
  } else {
    node_weights <- sqrt(igraph::degree(g))
  }
  vertex.size <- node_weights * node_scale
  vertex.frame.color <- "white"
  if(include_vertex_labels) {
    vertex.label.color <- rgb(0.1, 0.1, 0.1, 0.8)
  } else {
    vertex.label.color <- rgb(0, 0, 0, 0)
  }

  if(!is.null(assoc_matrix)) {
    edge_weights <- assoc_matrix[lower.tri(assoc_matrix)]
    edge_weights <- edge_weights[edge_weights != 0]
    if(length(edge_weights) > 0) {
      edge_weights <- edge_weights / ifelse(max(edge_weights) == 0, 1, max(edge_weights))
    }
    if(length(edge_weights) != length(igraph::E(g))) {
      stop("Edge weights do not match number of edges.")
    }
  } else {
    edge_weights <- rep(1, length(igraph::E(g)))
  }
  edge.width <- edge_weights * edge_scale
  edge.color <- "black"

  if(display_plot) {
    plot(g, vertex.color = node_color, vertex.label.font = 2,
        vertex.size = vertex.size, vertex.frame.color = vertex.frame.color,
        vertex.label.color = vertex.label.color, vertex.label.cex = 0.75,
        edge.color = edge.color, edge.width = edge.width,
        layout = coords, ...)
  }

  plot_summary <- list(graph = g, coords = coords, vertex.size = vertex.size,
                       vertex.frame.color = vertex.frame.color,
                       vertex.label.color = vertex.label.color,
                       vertex.label.font = 2, vertex.label.cex = 0.75,
                       vertex.color = node_color, edge.color = edge.color,
                       edge.width = edge.width, mark.groups = NULL,
                       mark.shape = 1, mark.col = NULL, mark.border = NULL)
  class(plot_summary) <- "dnapath_network_plot"
  invisible(plot_summary)
}


#' Plot function for 'dnapath_network_plot' object.
#'
#' @param x A 'dnapath_network_plot' object from \code{\link{plot_network}}.
#' @param ... Additional arguments are passed into
#' \code{\link[igraph]{plot.igraph}}.
#' @return Plots the network and invisibly returns \code{x}.
#' @export
plot.dnapath_network_plot <- function(x, ...) {
  check_igraph()
  plot(x$graph, vertex.color = x$vertex.color, vertex.label.font = x$vertex.label.font,
      vertex.size = x$vertex.size, vertex.frame.color = x$vertex.frame.color,
      vertex.label.color = x$vertex.label.color, vertex.label.cex = x$vertex.label.cex,
      edge.color = x$edge.color, edge.width = x$edge.width,
      layout = x$coords, mark.groups = x$mark.groups, mark.shape = x$mark.shape,
      mark.col = x$mark.col, mark.border = x$mark.border, ...)
  invisible(x)
}

#' Check that the igraph package is available
#' 
#' The network plots are drawn using the `igraph` package.
#' 
#' @return Returns TRUE (invisibly) if `igraph` is installed; otherwise an 
#' error is generated.
#' @keywords internal
check_igraph <- function() {
  if(!requireNamespace("igraph", quietly = TRUE)) {
    stop("The `igraph` package must be installed to plot networks. It can be ",
         'installed using install.packages("igraph").')
  }
  invisible(TRUE)
}
