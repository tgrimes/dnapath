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
