#' Gene expression in psoriasis and healthy skin
#'
#' RNA-seq gene expression from skin biopsies of 92 people with psoriasis
#' (lesional skin) and 82 healthy controls \insertCite{li14}{dnapath},
#' obtained from the Gene Expression Omnibus (accession GSE54456). Every
#' sample is from a different person. The data are restricted to the genes in
#' \code{\link{psoriasis_pathways}} that are expressed in skin (an RPKM of at
#' least 1 in at least 10\% of the samples).
#'
#' The genes are identified by Entrez gene IDs, which were obtained from the
#' gene symbols provided in GEO using the `org.Hs.eg.db` package (symbols that
#' were no longer current were looked up as aliases). If several symbols
#' corresponded to the same gene, the one with the highest mean expression was
#' kept. The script that creates the data is in the `data-raw` folder of the
#' package's source repository, \url{https://github.com/tgrimes/dnapath}.
#'
#' @format A list with three elements:
#' \describe{
#'   \item{expression}{A 174 by 361 matrix of gene expression values,
#'   log2(RPKM + 1). The rows are samples (named by GEO accession) and the
#'   columns are genes (named by Entrez gene ID). The 82 healthy samples come
#'   first.}
#'   \item{groups}{A vector of length 174 giving the group of each sample:
#'   "healthy" or "psoriasis".}
#'   \item{genes}{A data frame with columns `entrez` and `symbol`, giving the
#'   gene symbol of each gene. This can be passed to
#'   \code{\link{rename_genes}} to show gene symbols in the results.}
#' }
#' @source \url{https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE54456}
#' @references
#' \insertRef{li14}{dnapath}
"psoriasis"

#' Immune and inflammatory pathways related to psoriasis
#'
#' Twelve Reactome pathways \insertCite{milacic24}{dnapath} involved in the
#' immune and inflammatory processes that drive psoriasis, such as interleukin
#' 17, interleukin 23, and interferon signaling. The pathways were chosen by
#' name from the Reactome gene sets of the Molecular Signatures Database 
#' (MSigDB) \insertCite{subramanian05}{dnapath}, obtained with the `msigdbr`
#' package (as \code{\link{get_pathways}} does, but without its limits on
#' pathway size: the pathways have 6 to 78 genes). The script that creates 
#' them is in the `data-raw` folder of the package's source repository. The
#' MSigDB version is recorded in the "source" attribute. MSigDB gene sets are
#' released under the Creative Commons Attribution 4.0 license.
#'
#' @format A named list of 12 character vectors, each containing the Entrez
#' gene IDs of the genes in one pathway. The names are the MSigDB gene set
#' names.
#' @source \url{https://www.gsea-msigdb.org/gsea/msigdb/}
#' @references
#' \insertRef{milacic24}{dnapath}
#'
#' \insertRef{subramanian05}{dnapath}
"psoriasis_pathways"
