test_that("overlapping pathways are combined", {
  pathway_list <- list(a = as.character(1:10),
                       b = as.character(1:11),
                       c = as.character(20:30),
                       d = as.character(c(1:3, 40:50)))
  combined <- dnapath:::combine_overlapping_pathways(pathway_list, 0.9)
  expect_length(combined, 3)
  expect_equal(names(combined), c("a (See also: b)", "c", "d"))
  expect_equal(combined[[1]], as.character(1:11))
  # No pathways overlap by more than 95%.
  expect_equal(dnapath:::combine_overlapping_pathways(pathway_list, 0.95),
               pathway_list)
})

test_that("gene sets can be read from a GMT file", {
  file <- tempfile(fileext = ".gmt")
  writeLines(c("SET_A\tfirst set\tg1\tg2\tg3\tg2",
               "",
               "SET_B\thttp://example.org\tg4\tg5\t",
               "SET_C\tbig set\tg1\tg2\tg3\tg4\tg5\tg6"), file)
  sets <- read_gmt(file)
  expect_equal(names(sets), c("SET_A", "SET_B", "SET_C"))
  # Duplicate genes and empty fields are removed.
  expect_equal(sets$SET_A, c("g1", "g2", "g3"))
  expect_equal(sets$SET_B, c("g4", "g5"))
  
  expect_equal(names(read_gmt(file, min_size = 3, max_size = 5)), "SET_A")
  
  # Duplicate names are made unique, with a warning.
  file_dup <- tempfile(fileext = ".gmt")
  writeLines(c("A\tdesc\tg1\tg2", "A\tdesc\tg3\tg4", "B\tdesc\tg5"), file_dup)
  expect_warning(sets <- read_gmt(file_dup), "more than one gene set named: A")
  expect_equal(names(sets), c("A", "A_1", "B"))
  expect_warning(read_gmt(file, min_size = 10), "No pathways")
  # SET_A is entirely contained in SET_C, but they share only half of the
  # genes in either, so they are combined only with a low overlap limit.
  expect_length(read_gmt(file, overlap_limit = 0.9), 3)
  expect_length(read_gmt(file, overlap_limit = 0.4), 2)
  
  writeLines("only_a_name", file)
  expect_error(read_gmt(file), "separated by tabs")
})

test_that("pathways can be obtained from MSigDB", {
  skip_if_not_installed("msigdbr")
  skip_on_cran()
  # The first use of msigdbr downloads the MSigDB data.
  skip_if_offline()
  
  pathway_list <- get_pathways()
  expect_type(pathway_list, "list")
  expect_true(all(grepl("^REACTOME_", names(pathway_list))))
  sizes <- lengths(pathway_list)
  # Combining overlapping pathways can make a pathway larger than max_size.
  expect_true(all(sizes >= 10))
  expect_true(all(grepl("^[0-9]+$", unlist(pathway_list))))
  expect_match(attr(pathway_list, "source"), "^MSigDB")
  
  # The default subcollection depends on the collection.
  hallmark <- get_pathways("H", id_type = "symbol", 
                           max_size = 500, overlap_limit = NULL)
  expect_length(hallmark, 50)
  expect_true("STAT1" %in% hallmark$HALLMARK_INTERFERON_GAMMA_RESPONSE)
  
  expect_error(get_pathways("not a collection"), "No gene sets were found|Unknown")
})

test_that("gene identifiers can be mapped with org.Hs.eg.db", {
  skip_if_not_installed("org.Hs.eg.db")
  skip_if_not_installed("AnnotationDbi")
  
  map <- map_gene_ids(c("7157", "not a gene", NA, "7157"), from = "entrez", 
                      to = "symbol")
  expect_equal(map$from, c("7157", "not a gene", NA, "7157"))
  expect_equal(map$to, c("TP53", NA, NA, "TP53"))
  
  # Symbols that are no longer current are looked up as aliases. 
  # (A2BP1 is a former symbol of RBFOX1.)
  map <- map_gene_ids(c("TP53", "A2BP1"), from = "symbol", to = "entrez")
  expect_equal(map$to, c("7157", "54715"))
  map <- map_gene_ids(c("TP53", "A2BP1"), from = "symbol", to = "ensembl")
  expect_match(map$to, "^ENSG")
  
  # Renaming the genes in a set of results.
  data(psoriasis)
  data(psoriasis_pathways)
  results <- dnapath(psoriasis$expression, psoriasis_pathways[1:3], 
                     psoriasis$groups, n_perm = 10, seed = 1)
  renamed <- rename_genes(results, to = "symbol")
  expected <- psoriasis$genes$symbol[match(get_genes(results), 
                                           psoriasis$genes$entrez)]
  # Symbols can change between versions of org.Hs.eg.db, so nearly all (not
  # necessarily all) should match the symbols stored with the data.
  expect_gt(mean(get_genes(renamed) == expected), 0.95)
  expect_true(all(c("STAT3", "IL36G", "IL17RA") %in% get_genes(renamed)))
})

test_that("the psoriasis data are consistent", {
  data(psoriasis)
  data(psoriasis_pathways)
  x <- psoriasis$expression
  expect_equal(dim(x), c(174, 361))
  expect_equal(as.vector(table(psoriasis$groups)[c("healthy", "psoriasis")]), 
               c(82, 92))
  # The healthy controls come first.
  expect_equal(psoriasis$groups, rep(c("healthy", "psoriasis"), c(82, 92)))
  expect_equal(psoriasis$genes$entrez, colnames(x))
  expect_false(anyNA(psoriasis$genes$symbol))
  expect_true(all(colnames(x) %in% unlist(psoriasis_pathways)))
  expect_length(psoriasis_pathways, 12)
  expect_true(all(x >= 0))
})

test_that("the summary reports the genes analyzed and the pathway size", {
  data(psoriasis)
  data(psoriasis_pathways)
  results <- dnapath(psoriasis$expression, psoriasis_pathways, 
                     psoriasis$groups, n_perm = 10, seed = 1)
  tab <- summary(results)
  expect_equal(tab$n_genes, unname(sapply(results$pathway, function(path) 
    length(path$genes))))
  expect_equal(tab$pathway_size, unname(lengths(psoriasis_pathways)))
  # Most of the beta defensin genes are not expressed in skin.
  i <- which(tab$pathway == "REACTOME_BETA_DEFENSINS")
  expect_lt(tab$n_genes[i], tab$pathway_size[i])
  expect_output(print(results[[i]]), "genes in the pathway, [0-9]+ are not in the data")
  # The empty summary has the same columns.
  expect_equal(names(summary(results[integer(0)]))[-5], names(tab)[-5])
})

test_that("mismatched gene identifiers give an informative error", {
  data(psoriasis)
  data(psoriasis_pathways)
  x <- psoriasis$expression
  colnames(x) <- psoriasis$genes$symbol
  expect_error(dnapath(x, psoriasis_pathways, psoriasis$groups, n_perm = 2),
               "same type of gene identifier")
})

test_that("chains of overlapping pathways are combined", {
  # A overlaps B and B overlaps C, but A and C do not overlap enough. All 
  # three are combined, and no genes are lost.
  A <- paste0("g", 1:20)
  B <- paste0("g", 3:22)
  C <- paste0("g", 5:24)
  combined <- dnapath:::combine_overlapping_pathways(
    list(A = A, B = B, C = C, D = c("x1", "x2")), 0.75)
  expect_equal(names(combined), c("A (See also: B; C)", "D"))
  expect_setequal(combined[[1]], union(A, union(B, C)))
})

test_that("renaming reports unmapped genes and shared names", {
  # Two genes mapped to the same name.
  expect_warning(renamed <- rename_genes(c("a", "b", "c"), 
                                         cbind(c("a", "b"), c("X", "X"))),
                 "more than one gene is named: X")
  expect_equal(renamed, c("X", "X", "c"))
  
  skip_if_not_installed("org.Hs.eg.db")
  skip_if_not_installed("AnnotationDbi")
  expect_message(renamed <- rename_genes(c("7157", "not a gene"), to = "symbol"),
                 "No symbol was found for 1 of the 2 genes")
  expect_equal(renamed, c("TP53", "not a gene"))
  # Versioned Ensembl IDs are matched without their version.
  map <- map_gene_ids(c("ENSG00000141510.12", "ENSG00000141510"), 
                      from = "ensembl", to = "symbol")
  expect_equal(map$from, c("ENSG00000141510.12", "ENSG00000141510"))
  expect_equal(map$to, c("TP53", "TP53"))
})
