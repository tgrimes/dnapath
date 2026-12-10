# Creates the `psoriasis` and `psoriasis_pathways` datasets.
#
# Data: GEO series GSE54456 (Li et al., 2014, J Invest Dermatol 134:1828-1838).
# RNA-seq of lesional skin from 92 people with psoriasis and normal skin from
# 82 healthy controls; every sample is from a different person. GEO provides
# RPKM values with genes labelled by gene symbol (2014 annotation).
#
# Pathways: Reactome gene sets from MSigDB (via the msigdbr package), as
# Entrez gene IDs. MSigDB gene sets are released under CC BY 4.0.
#
# Requires: GEOquery, msigdbr, AnnotationDbi, org.Hs.eg.db.
# Run from the package root: source("data-raw/psoriasis.R")

library(GEOquery)
library(AnnotationDbi)
library(org.Hs.eg.db)

dir <- tempdir()
options(timeout = 600)

#
# 1. Expression data and sample labels.
#
rpkm_file <- file.path(dir, "GSE54456_RPKM_samples.txt.gz")
if(!file.exists(rpkm_file)) {
  download.file(paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE54nnn/",
                       "GSE54456/suppl/GSE54456_RPKM_samples.txt.gz"),
                rpkm_file, mode = "wb")
}
rpkm <- read.delim(gzfile(rpkm_file), check.names = FALSE)
symbols <- rpkm[[1]]
rpkm <- as.matrix(rpkm[, -1])

gse <- getGEO("GSE54456", destdir = dir, GSEMatrix = TRUE, getGPL = FALSE)[[1]]
samples <- Biobase::pData(gse)
stopifnot(all(samples$title %in% colnames(rpkm)))
tissue <- sub("^tissue type: ", "", samples$characteristics_ch1)
groups <- c("normal skin" = "healthy",
            "lesional psoriatic skin" = "psoriasis")[tissue]
stopifnot(!anyNA(groups))
# Label the columns with the GEO sample accessions.
rpkm <- rpkm[, samples$title]
colnames(rpkm) <- samples$geo_accession

#
# 2. Map the gene symbols to Entrez gene IDs. Symbols that are not current
#    are looked up as aliases, but only if the alias identifies a single gene.
#
entrez <- mapIds(org.Hs.eg.db, keys = symbols, keytype = "SYMBOL",
                 column = "ENTREZID", multiVals = "first")
alias <- mapIds(org.Hs.eg.db, keys = symbols[is.na(entrez)], keytype = "ALIAS",
                column = "ENTREZID", multiVals = "list")
alias <- vapply(alias, function(ids) {
  if(length(ids) == 1 && !is.na(ids)) ids else NA_character_
}, character(1))
entrez[is.na(entrez)] <- alias
keep <- !is.na(entrez)
rpkm <- rpkm[keep, ]
entrez <- unname(entrez[keep])
# If several symbols map to one gene, keep the one with the highest mean.
ord <- order(rowMeans(rpkm), decreasing = TRUE)
rpkm <- rpkm[ord, ]
entrez <- entrez[ord]
keep <- !duplicated(entrez)
rpkm <- rpkm[keep, ]
rownames(rpkm) <- entrez[keep]

#
# 3. Pathways: Reactome gene sets related to the immune and inflammatory
#    processes that drive psoriasis.
#
pathway_names <- c(
  "REACTOME_INTERLEUKIN_17_SIGNALING",
  "REACTOME_INTERLEUKIN_23_SIGNALING",
  "REACTOME_INTERLEUKIN_36_PATHWAY",
  "REACTOME_INTERLEUKIN_6_FAMILY_SIGNALING",
  "REACTOME_INTERLEUKIN_12_FAMILY_SIGNALING",
  "REACTOME_TNF_SIGNALING",
  "REACTOME_INTERFERON_ALPHA_BETA_SIGNALING",
  "REACTOME_ISG15_ANTIVIRAL_MECHANISM",
  "REACTOME_CHEMOKINE_RECEPTORS_BIND_CHEMOKINES",
  "REACTOME_INFLAMMASOMES",
  "REACTOME_BETA_DEFENSINS",
  "REACTOME_METAL_SEQUESTRATION_BY_ANTIMICROBIAL_PROTEINS"
)
gene_sets <- msigdbr::msigdbr(db_species = "HS", species = "human",
                              collection = "C2", subcollection = "CP:REACTOME")
gene_sets <- gene_sets[gene_sets$gs_name %in% pathway_names, ]
stopifnot(setequal(unique(gene_sets$gs_name), pathway_names))
psoriasis_pathways <- lapply(pathway_names, function(name) {
  sort(unique(as.character(gene_sets$ncbi_gene[gene_sets$gs_name == name])))
})
names(psoriasis_pathways) <- pathway_names
msigdb_version <- unique(gene_sets$db_version)

#
# 4. Keep the pathway genes that are expressed: an RPKM of at least 1 in at
#    least 10% of the samples. (Genes that are induced only in lesions are
#    kept, since lesional skin makes up about half of the samples.)
#
pathway_genes <- unique(unlist(psoriasis_pathways))
is_expressed <- rowMeans(rpkm >= 1) >= 0.1
genes <- rownames(rpkm)[rownames(rpkm) %in% pathway_genes & is_expressed]
genes <- genes[order(as.numeric(genes))]

# log2(RPKM + 1), rounded to reduce the size of the data.
expression <- round(log2(t(rpkm[genes, ]) + 1), 3)

# Order the samples so that the healthy controls come first (group 1).
ord <- order(groups != "healthy")
expression <- expression[ord, ]
groups <- unname(groups[ord])

# Gene symbols for displaying results (current symbols from org.Hs.eg.db).
gene_info <- data.frame(
  entrez = genes,
  symbol = unname(mapIds(org.Hs.eg.db, keys = genes, keytype = "ENTREZID",
                         column = "SYMBOL")),
  stringsAsFactors = FALSE)

psoriasis <- list(expression = expression, groups = groups, genes = gene_info)
attr(psoriasis, "source") <- paste0(
  "GEO GSE54456; log2(RPKM + 1); gene IDs mapped with org.Hs.eg.db ",
  packageVersion("org.Hs.eg.db"))
attr(psoriasis_pathways, "source") <- paste0("MSigDB ", msigdb_version,
                                             " (C2:CP:REACTOME) via msigdbr")

cat("Samples:", nrow(expression), "\n")
print(table(groups))
cat("Genes:", ncol(expression), "\n")
print(sapply(psoriasis_pathways, function(p)
  c(size = length(p), expressed = sum(p %in% genes))))

usethis::use_data(psoriasis, psoriasis_pathways, overwrite = TRUE,
                  compress = "xz")
