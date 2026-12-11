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
  # The name of the reverse-complemented sequence is followed by " (-)", and
  # the other name by an invisible text of the same width.
  labels <- ggplot2::get_guide_data(p, "y.sec")$.label
  expect_identical(vapply(labels, deparse, ""),
                   c('paste("chrQ1", phantom(" (-)"))', 'paste("chrQ2", " (-)")'))
})

test_that("makeOxfordPlots leaves the query sequences unchanged when diag is FALSE", {
  gb <- permutationVectorToGBreaks(c(1, 2, 3, -8, 5, 6, 7, -4), qsplit = c(3, 5))
  p <- makeOxfordPlots(gb, diag = FALSE)
  expect_identical(as.character(p$data$strand), as.character(strand(gb)))
  skip_if_not(exists("get_guide_data", asNamespace("ggplot2")))
  expect_identical(ggplot2::get_guide_data(p, "y.sec")$.label, c("chrQ1", "chrQ2"))
})

test_that("makeOxfordPlots does not reverse-complement a single query sequence", {
  # So that its coordinates remain the original ones.
  gb <- reverse(exampleColinear5, query = TRUE)
  p <- makeOxfordPlots(gb)
  expect_identical(as.character(p$data$strand), rep("-", length(gb)))
  expect_identical(p$data$query.end, start(gb$query))
})

test_that("makeOxfordPlots orients the query sequences as in the plot of a reference", {
  gb <- permutationVectorToGBreaks(c(1, 2, 3, -8, 5, 6, 7, -4), qsplit = c(3, 5))
  chrQ2 <- gb[4:8]
  # Alone, chrQ2 is not reverse-complemented ...
  expect_identical(as.character(makeOxfordPlots(chrQ2)$data$strand),
                   c("-", "+", "+", "+", "-"))
  # ... unless it is in the plot of gb.
  p <- makeOxfordPlots(chrQ2, diag = gb)
  expect_identical(as.character(p$data$strand), c("+", "-", "-", "-", "+"))
  # The coordinates are the same as in the plot of gb, where chrQ1 comes first.
  full <- makeOxfordPlots(gb)$data[4:8, ]
  expect_equal(p$data$query.start, full$query.start - seqlengths(gb$query)[["chrQ1"]])
  # Missing sequence lengths are taken from the reference.
  query <- chrQ2$query
  seqlengths(query) <- NA
  chrQ2$query <- query
  expect_equal(makeOxfordPlots(chrQ2, diag = gb)$data$query.start, p$data$query.start)
  expect_error(makeOxfordPlots(chrQ2, diag = "gb"), "diag")
})

test_that("makeOxfordPlots keeps the coordinates of the alignments as text", {
  # The query sequences are reordered and chrQ2 is reverse-complemented: the
  # text still gives the coordinates and the strands of the input.
  gb <- permutationVectorToGBreaks(c(1, 2, 3, -8, 5, 6, 7, -4), qsplit = c(3, 5))
  seqlevels(gb$query) <- c("chrQ2", "chrQ1")
  p <- makeOxfordPlots(gb)
  expect_identical(p$data$text[c(1, 4)],
                   c("chrT1:100-189:+<br>chrQ1:100-189", "chrT1:400-489:-<br>chrQ2:500-589"))
  expect_identical(p$data$text, paste0(as.character(gb), "<br>", as.character(gb$query)))
  # The rows of the data are in the order of the input.
  expect_equal(p$data$start, start(gb))
  # ggplot2 ignores the aesthetic to which the text is mapped, without warning.
  expect_true("text" %in% names(p$mapping))
  expect_no_warning(ggplot2::ggplot_build(p))
})

test_that("makeOxfordPlots colours by strand by default", {
  skip_if_not(exists("get_guide_data", asNamespace("ggplot2")))
  p <- makeOxfordPlots(exampleInversion)
  expect_identical(ggplot2::get_guide_data(p, "colour")$.label, c("+", "-"))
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
