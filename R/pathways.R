#' Obtain pathways (gene sets) from MSigDB
#'
#' Pathways are the units of the differential network analysis:
#' \code{\link{dnapath}} estimates and compares a network for each pathway.
#' This function provides human pathways from the Molecular Signatures
#' Database (MSigDB) \insertCite{subramanian05,liberzon15}{dnapath} using the
#' `msigdbr` package \insertCite{msigdbr}{dnapath}. Any of the MSigDB
#' collections can be used, such as Reactome pathways
#' \insertCite{milacic24}{dnapath} (the default), the Hallmark gene sets,
#' WikiPathways, or Gene Ontology terms. Gene sets from other sources can be
#' read from a GMT file using \code{\link{read_gmt}}.
#'
#' The `msigdbr` package downloads the MSigDB data the first time it is used
#' (this requires an internet connection) and stores it for later use. The
#' MSigDB version is recorded in the "source" attribute of the result.
#'
#' @param collection The MSigDB collection, such as "C2" (curated gene sets,
#' which include the canonical pathways), "H" (Hallmark gene sets), or "C5"
#' (Gene Ontology). See `msigdbr::msigdbr_collections()` for the options.
#' @param subcollection The MSigDB subcollection, such as "CP:REACTOME",
#' "CP:WIKIPATHWAYS", or "GO:BP". Set to NULL to use the whole collection.
#' Defaults to "CP:REACTOME" (Reactome pathways) when `collection` is "C2",
#' and to NULL otherwise.
#' @param id_type The type of gene identifier to return: "entrez" (NCBI
#' gene IDs, the default), "symbol", or "ensembl". This should match the
#' gene identifiers used in the expression data.
#' @param min_size,max_size Pathways with fewer than `min_size` genes or more
#' than `max_size` genes are removed. Defaults to 10 and 50. Small pathways
#' have few connections to test; large pathways need more samples for their
#' networks to be estimated well, and take longer to analyze.
#' @param overlap_limit (Optional) If two pathways share more than this
#' fraction of their genes (the number of shared genes divided by the number
#' of genes in either), they are combined into one pathway. Defaults to 0.9.
#' Set to NULL to keep all pathways as they are. A combined pathway can have more
#' than `max_size` genes.
#' @return A named list of character vectors. Each vector contains the genes
#' in one pathway, and the names are the MSigDB gene set names (for
#' example, "REACTOME_INTERLEUKIN_17_SIGNALING"). This can be used for the
#' `pathway_list` argument of \code{\link{dnapath}}.
#' @references
#' \insertRef{subramanian05}{dnapath}
#'
#' \insertRef{liberzon15}{dnapath}
#'
#' \insertRef{milacic24}{dnapath}
#'
#' \insertRef{msigdbr}{dnapath}
#' @seealso
#' \code{\link{read_gmt}} to use gene sets from other sources, and
#' \code{\link{rename_genes}} to convert gene identifiers.
#' @export
#' @examples
#' \donttest{
#' # The first use of msigdbr downloads the MSigDB data.
#' if(requireNamespace("msigdbr", quietly = TRUE)) {
#'   # Reactome pathways with 10 to 50 genes, as Entrez gene IDs.
#'   pathway_list <- get_pathways()
#'   length(pathway_list)
#'   pathway_list[1:2]
#'
#'   # The Hallmark gene sets, as gene symbols.
#'   hallmark <- get_pathways("H", id_type = "symbol",
#'                            max_size = 500)
#' }
#' }
get_pathways <- function(collection = "C2", 
                         subcollection = if(collection == "C2") "CP:REACTOME",
                         id_type = c("entrez", "symbol", "ensembl"),
                         min_size = 10, max_size = 50, overlap_limit = 0.9) {
  if(!requireNamespace("msigdbr", quietly = TRUE)) {
    stop("The `msigdbr` package must be installed to use get_pathways(). It ",
         'can be installed using install.packages("msigdbr"). Alternatively, ',
         "gene sets can be read from a GMT file using read_gmt().")
  }
  if(utils::packageVersion("msigdbr") < "24.1.0") {
    stop("get_pathways() requires version 24.1.0 or later of the `msigdbr` ",
         "package (version ", utils::packageVersion("msigdbr"), " is ",
         'installed). It can be updated using install.packages("msigdbr").')
  }
  id_type <- match.arg(id_type)
  id_column <- c(entrez = "ncbi_gene", symbol = "gene_symbol",
                 ensembl = "ensembl_gene")[[id_type]]

  gene_sets <- msigdbr::msigdbr(db_species = "HS", species = "human",
                                collection = collection,
                                subcollection = subcollection)
  if(nrow(gene_sets) == 0) {
    stop("No gene sets were found for collection = \"", collection, '"',
         if(!is.null(subcollection))
           paste0(' and subcollection = "', subcollection, '"'),
         ". See msigdbr::msigdbr_collections() for the options.")
  }

  genes <- as.character(gene_sets[[id_column]])
  keep <- !is.na(genes) & genes != ""
  pathway_list <- split(genes[keep], gene_sets$gs_name[keep])
  pathway_list <- prepare_pathways(pathway_list, min_size, max_size,
                                   overlap_limit)

  attr(pathway_list, "source") <- paste0(
    "MSigDB ", paste(unique(gene_sets$db_version), collapse = ", "), ": ",
    collection, if(!is.null(subcollection)) paste0(" (", subcollection, ")"))
  return(pathway_list)
}


#' Read pathways (gene sets) from a GMT file
#'
#' The GMT (Gene Matrix Transposed) format is a common way to share gene
#' sets. Each line of the file describes one gene set: its name, a
#' description, and then the genes it contains, all separated by tabs. Gene
#' sets in this format can be downloaded from MSigDB, WikiPathways, Enrichr,
#' and many other sources.
#'
#' @param file The path (or URL) of the GMT file.
#' @param min_size,max_size Gene sets with fewer than `min_size` genes or more
#' than `max_size` genes are removed. By default, no gene sets are removed.
#' @param overlap_limit (Optional) If two gene sets share more than this
#' fraction of their genes, they are combined into one. See
#' \code{\link{get_pathways}}. By default, gene sets are not combined.
#' @return A named list of character vectors, one for each gene set. If
#' several gene sets have the same name, a suffix is added to make the names
#' unique (with a warning). This can
#' be used for the `pathway_list` argument of \code{\link{dnapath}}.
#' @seealso \code{\link{get_pathways}}
#' @export
#' @examples
#' # Write two small gene sets to a temporary GMT file, then read them.
#' file <- tempfile(fileext = ".gmt")
#' writeLines(c("SET_A\tan example\t3576\t3592\t7124",
#'              "SET_B\tanother example\t3458\t3586\t3592\t7124"), file)
#' read_gmt(file)
read_gmt <- function(file, min_size = 1, max_size = Inf, overlap_limit = NULL) {
  lines <- readLines(file, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  fields <- strsplit(lines, "\t", fixed = TRUE)
  if(any(lengths(fields) < 2)) {
    stop("Each line of a GMT file should contain a gene set name, a ",
         "description, and the genes, separated by tabs.")
  }
  pathway_list <- lapply(fields, function(f) {
    genes <- trimws(f[-(1:2)])
    genes[nzchar(genes)]
  })
  set_names <- vapply(fields, function(f) f[1], character(1))
  if(anyDuplicated(set_names)) {
    duplicates <- unique(set_names[duplicated(set_names)])
    warning("The GMT file contains more than one gene set named: ",
            paste(duplicates, collapse = ", "), ". These were made unique by ",
            "adding a suffix (\"_1\", \"_2\", ...).")
    set_names <- make.unique(set_names, sep = "_")
  }
  names(pathway_list) <- set_names
  prepare_pathways(pathway_list, min_size, max_size, overlap_limit)
}


#' Map between gene identifiers
#'
#' Finds the gene symbol, Entrez gene ID, or Ensembl gene ID that corresponds
#' to each of a set of human genes, using the `org.Hs.eg.db` annotation
#' package \insertCite{orghs}{dnapath}. This works offline once
#' `org.Hs.eg.db` is installed. When converting from gene symbols, symbols
#' that are no longer current are looked up as aliases, as long as the alias
#' identifies a single gene.
#'
#' A good practice is to use stable identifiers, such as Entrez gene IDs,
#' throughout the analysis and to convert to gene symbols only when looking
#' at the results: symbols are easier to read, but some are ambiguous and
#' they change over time. \code{\link{rename_genes}} uses this function to
#' convert the genes in the results.
#'
#' @param genes A vector of gene identifiers. Ensembl IDs may include a version 
#' suffix (such as ".12"), which is ignored.
#' @param from The type of identifier in `genes`: "entrez", "symbol", or
#' "ensembl".
#' @param to The type of identifier to map to: "symbol", "entrez", or
#' "ensembl".
#' @return A data frame with two columns, `from` and `to`, containing each
#' gene in `genes` and the corresponding identifier (NA if none was found).
#' If a gene corresponds to more than one identifier, the first is used.
#' @references
#' \insertRef{orghs}{dnapath}
#' @seealso \code{\link{rename_genes}}
#' @export
#' @examples
#' if(requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
#'   map_gene_ids(c("7157", "3576", "3592"), from = "entrez", to = "symbol")
#' }
map_gene_ids <- function(genes, from = c("entrez", "symbol", "ensembl"),
                         to = c("symbol", "entrez", "ensembl")) {
  from <- match.arg(from)
  to <- match.arg(to)
  if(!requireNamespace("org.Hs.eg.db", quietly = TRUE) ||
     !requireNamespace("AnnotationDbi", quietly = TRUE)) {
    stop("The `org.Hs.eg.db` and `AnnotationDbi` packages must be installed ",
         "to map gene identifiers. They can be installed using ",
         'BiocManager::install("org.Hs.eg.db"). Alternatively, provide your ',
         "own mapping to rename_genes() using the `gene_mat` argument.")
  }
  keytypes <- c(entrez = "ENTREZID", symbol = "SYMBOL", ensembl = "ENSEMBL")
  genes <- as.character(genes)
  # Ensembl IDs may have a version suffix (for example, "ENSG00000141510.12"),
  # which is removed for the lookup.
  query <- if(from == "ensembl") sub("\\.[0-9]+$", "", genes) else genes
  unique_genes <- unique(query[!is.na(query)])
  db <- org.Hs.eg.db::org.Hs.eg.db

  # Looks up keys of a given type; keys that are not in the database are NA.
  # (Keys that are not in the database give an error in mapIds(), so only
  # the keys that are present are looked up.)
  lookup <- function(keys, keytype, column) {
    out <- rep(NA_character_, length(keys))
    valid <- !is.na(keys) & keys %in% AnnotationDbi::keys(db, keytype)
    if(any(valid)) {
      out[valid] <- unname(suppressMessages(AnnotationDbi::mapIds(
        db, keys = keys[valid], keytype = keytype, column = column,
        multiVals = "first")))
    }
    out
  }
  
  mapped <- lookup(unique_genes, keytypes[[from]], keytypes[[to]])

  if(from == "symbol") {
    # Symbols that are not current are looked up as aliases, if the alias
    # identifies a single gene.
    is_missing <- is.na(mapped)
    aliases <- unique_genes[is_missing]
    aliases <- aliases[aliases %in% AnnotationDbi::keys(db, "ALIAS")]
    if(length(aliases) > 0) {
      entrez <- suppressMessages(AnnotationDbi::mapIds(
        db, keys = aliases, keytype = "ALIAS", column = "ENTREZID",
        multiVals = "list"))
      entrez <- vapply(entrez, function(ids) {
        if(length(ids) == 1) ids else NA_character_
      }, character(1))
      found <- if(to == "entrez") {
        entrez
      } else {
        lookup(entrez, "ENTREZID", keytypes[[to]])
      }
      mapped[match(aliases, unique_genes)] <- found
    }
  }

  data.frame(from = genes, to = mapped[match(query, unique_genes)],
             stringsAsFactors = FALSE)
}


#' Filter and combine the pathways in a pathway list
#'
#' This is an internal function used by \code{\link{get_pathways}} and
#' \code{\link{read_gmt}}. Duplicate genes are removed from each pathway,
#' pathways outside of the size limits are removed, and overlapping pathways
#' are combined.
#'
#' @param pathway_list A named list of gene sets.
#' @param min_size,max_size The size limits.
#' @param overlap_limit The overlap limit used by
#' \code{\link{combine_overlapping_pathways}}, or NULL.
#' @return The modified pathway list.
#' @keywords internal
prepare_pathways <- function(pathway_list, min_size, max_size, overlap_limit) {
  pathway_list <- lapply(pathway_list, function(genes) unique(genes))
  sizes <- lengths(pathway_list)
  pathway_list <- pathway_list[sizes >= min_size & sizes <= max_size]
  if(length(pathway_list) == 0) {
    warning("No pathways have between ", min_size, " and ", max_size,
            " genes.")
  }
  if(!is.null(overlap_limit)) {
    pathway_list <- combine_overlapping_pathways(pathway_list, overlap_limit)
  }
  return(pathway_list)
}


#' Modify a pathway list to combine overlapping pathways.
#'
#' @param pathway_list A named list of gene sets.
#' @param overlap_limit A fraction between 0 and 1. If two pathways
#' overlap by more than this amount, they are combined into one pathway.
#' @return A modified list with overlapping pathways combined together.
#' @keywords internal
combine_overlapping_pathways <- function(pathway_list, overlap_limit = 0.9) {
  if((overlap_limit >= 1) || (overlap_limit <= 0)) {
    warning("`overlap_limit` is not between 0 and 1. Returning pathway list",
            " unchanged.")
    return(pathway_list)
  }

  n <- length(pathway_list)
  if(n < 2) {
    return(pathway_list)
  }

  # Determine which pathways are similar. Two pathways are similar if the
  # number of genes they share, divided by the number of genes in either of
  # them (the Jaccard index), is above the overlap limit.
  #
  # To count shared genes without comparing every pair of pathways directly,
  # an index is created that lists, for each gene, the pathways containing it.
  # The pathways that share a gene with pathway i are then found by looking up
  # each of its genes, and tabulating how often each pathway comes up gives
  # the size of the intersection with every other pathway at once.
  genes_by_pathway <- lapply(pathway_list, unique)
  sizes <- lengths(genes_by_pathway)
  gene_ids <- match(unlist(genes_by_pathway, use.names = FALSE),
                    unique(unlist(genes_by_pathway, use.names = FALSE)))
  pathway_ids <- rep(seq_len(n), sizes)
  genes_by_pathway <- unname(split(gene_ids, factor(pathway_ids, levels = seq_len(n))))
  pathways_by_gene <- split(pathway_ids, gene_ids)

  similar_to <- diag(FALSE, n)
  for(i in 2:n) {
    if(sizes[i] == 0)
      next
    j <- 1:(i - 1)
    len_intersect <- tabulate(
      unlist(pathways_by_gene[genes_by_pathway[[i]]], use.names = FALSE),
      nbins = n)[j]
    len_union <- sizes[i] + sizes[j] - len_intersect
    similar_to[i, j] <- (len_intersect > 0) &
      ((len_intersect / len_union) > overlap_limit)
  }
  # Combine the pathways in groups: two pathways are in the same group if 
  # they are similar, or if they are linked through a chain of similar 
  # pathways (for example, if A is similar to B and B is similar to C, then
  # A, B, and C form one group even if A and C are not similar). Each group 
  # is labeled by its first pathway (`root`), using a union-find structure.
  root <- seq_len(n)
  find_root <- function(i) {
    while(root[i] != i) i <- root[i]
    i
  }
  pairs <- which(similar_to, arr.ind = TRUE)
  for(k in seq_len(nrow(pairs))) {
    a <- find_root(pairs[k, 1])
    b <- find_root(pairs[k, 2])
    if(a != b) {
      root[max(a, b)] <- min(a, b)
    }
  }
  root <- vapply(seq_len(n), find_root, integer(1))
  
  # Each group becomes one pathway: it is named after the first pathway in 
  # the group (with the others listed), and contains all of their genes.
  original_names <- names(pathway_list)
  for(i in unique(root[duplicated(root)])) {
    members <- which(root == i)
    others <- members[members != i]
    names(pathway_list)[i] <- paste0(original_names[i], " (See also: ",
                                     paste0(original_names[others], 
                                            collapse = "; "), ")")
    pathway_list[[i]] <- unique(unlist(pathway_list[members], 
                                       use.names = FALSE))
  }
  
  is_merged <- root != seq_len(n)
  if(any(is_merged)) {
    pathway_list <- pathway_list[!is_merged]
  }
  return(pathway_list)
}
