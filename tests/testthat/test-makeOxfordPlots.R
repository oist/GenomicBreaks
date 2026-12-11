test_that("makeOxfordPlots reorders and reverse-complements query sequences", {
  # chrQ2 is aligned in the opposite orientation, with an inversion longer
  # than its flanks.
  gb <- permutationVectorToGBreaks(c(1, 2, 3, -8, 5, 6, 7, -4), qsplit = c(3, 5))
  seqlevels(gb$query) <- c("chrQ2", "chrQ1")
  p <- makeOxfordPlots(gb)
  d <- p$data[order(p$data$start), ]
  # The flanks of the inversion are on the plus strand ...
  expect_identical(as.character(d$strand), c("+", "+", "+", "+", "-", "-", "-", "+"))
  # ... and in the same order as on the target, with the inversion between them.
  expect_identical(rank(pmin(d$query.start, d$query.end)), c(1, 2, 3, 4, 7, 6, 5, 8))
  skip_if_not(exists("get_guide_data", asNamespace("ggplot2")))
  expect_identical(ggplot2::get_guide_data(p, "y.sec")$.label, c("chrQ1", "chrQ2 (-)"))
})

test_that("makeOxfordPlots leaves the query sequences unchanged when diag is FALSE", {
  gb <- permutationVectorToGBreaks(c(1, 2, 3, -8, 5, 6, 7, -4), qsplit = c(3, 5))
  p <- makeOxfordPlots(gb, diag = FALSE)
  expect_identical(as.character(p$data$strand), as.character(strand(gb)))
})

test_that("makeOxfordPlots does not reverse-complement a single query sequence", {
  # So that its coordinates remain the original ones.
  gb <- reverse(exampleColinear5, query = TRUE)
  p <- makeOxfordPlots(gb)
  expect_identical(as.character(p$data$strand), rep("-", length(gb)))
  expect_identical(p$data$query.end, start(gb$query))
})

test_that("makeOxfordPlots uses no deprecated ggplot2 feature", {
  # Turn deprecation warnings, which are shown at most once per session when
  # the deprecated feature is used in a package, into errors.
  op <- options(lifecycle_verbosity = "error")
  on.exit(options(op), add = TRUE)
  for (type in c("line", "point"))
    for (col in c("seqnames", "strand", "score"))
      expect_no_error(ggplot2::ggplot_build(makeOxfordPlots(exampleTranslocation, type = type, col = col)))
})
