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
  # The name of the reverse-complemented sequence is followed by " (-)", in
  # the same string (a text that starts with a space loses it in SVG files),
  # and the other name by an invisible text of the same width.
  labels <- ggplot2::get_guide_data(p, "y.sec")$.label
  expect_identical(vapply(labels, deparse, ""),
                   c('paste("chrQ1", phantom(" (-)"))', '"chrQ2 (-)"'))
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

test_that("makeOxfordPlots merges the alignments that a resolution can not tell apart", {
  # Alignments of 90 bases, 10 bases apart, on sequences of 900 and 1000
  # bases: a pixel is 10 bases at a resolution of 100, and 20 at 50.
  gb <- permutationVectorToGBreaks(c(1, 2, 3, -8, 5, 6, 7, -4), qsplit = c(3, 5))
  complete <- makeOxfordPlots(gb)$data
  # Gaps of one pixel or more are kept.
  expect_identical(makeOxfordPlots(gb, resolution = 100)$data, complete)
  # Shorter gaps are not: the alignments that follow each other on a diagonal
  # become one line, from the start of the first to the end of the last.
  merged <- makeOxfordPlots(gb, resolution = 50)$data
  expect_equal(merged[, c("start", "end", "query.start", "query.end")],
               data.frame(start = c(100, 400, 500, 800), end = c(389, 489, 789, 889),
                          query.start = c(100, 412, 801, 812), query.end = c(389, 501, 512, 901)))
  expect_identical(as.character(merged$strand), c("+", "+", "-", "+"))
  # The lines that are one alignment are not changed.
  unchanged <- c("start", "end", "strand", "query.start", "query.end", "seqnames", "text")
  expect_equal(merged[c(2, 4), unchanged], complete[c(4, 8), unchanged], ignore_attr = TRUE)
  # The text of the other lines gives the ranges that their alignments span
  # in the object, where chrQ2 is not reverse-complemented, and their number.
  expect_identical(merged$text[c(1, 3)],
                   c("chrT1:100-389:+<br>chrQ1:100-389<br>3 alignments",
                     "chrT1:500-789:+<br>chrQ2:200-489<br>3 alignments"))
})

test_that("makeOxfordPlots does not merge alignments of different diagonals, sequences or colours", {
  # At a resolution of 20, a pixel is 100 bases: all gaps are shorter.
  # Colinear alignments on diagonals that are 200 bases apart
  gb <- GBreaks(target = GRanges(c("chrA:101-200:+", "chrA:211-300:+", "chrA:311-400:+"), seqlengths = c(chrA = 2000)),
                query  = GRanges(c("chrB:101-200",   "chrB:411-500",   "chrB:511-600"),   seqlengths = c(chrB = 2000)))
  merged <- makeOxfordPlots(gb, resolution = 20)$data
  expect_equal(merged$start, c(101, 211))
  expect_equal(merged$end,   c(200, 400))
  # Same diagonal, opposite strands
  strand(gb) <- c("+", "-", "+")
  expect_identical(nrow(makeOxfordPlots(gb, resolution = 20)$data), 3L)
  # Same diagonal in the plot, where the sequences are put end to end, but
  # different sequences
  gb <- GBreaks(target = GRanges(c("chrA:901-1000:+", "chrB:1-100:+"), seqlengths = c(chrA = 1000, chrB = 1000)),
                query  = GRanges(c("chrC:901-1000",   "chrD:1-100"),   seqlengths = c(chrC = 1000, chrD = 1000)))
  expect_equal(makeOxfordPlots(gb, resolution = 20)$data$start, c(901, 1001))
  # Colours: alignments that follow each other are merged when they have the
  # same score, when the score gives the colour.
  gb <- exampleColinear5
  score(gb) <- c(1, 1, 2, 2, 2)
  pixels <- sum(seqlengths(forceSeqLengths(gb))) / 100   # A pixel of 100 bases
  expect_identical(nrow(makeOxfordPlots(gb, resolution = pixels)$data), 1L)
  byScore <- makeOxfordPlots(gb, resolution = pixels, col = "score")$data
  expect_equal(byScore$score, c(1, 2))
  # Otherwise the scores are summed.
  expect_equal(makeOxfordPlots(gb, resolution = pixels)$data$score, 8)
})

test_that("makeOxfordPlots removes the lines shorter than minPixels", {
  gb <- permutationVectorToGBreaks(c(1, 2, 3, -8, 5, 6, 7, -4), qsplit = c(3, 5))
  # A pixel is 20 bases: the merged lines are 290 bases long and the others 90.
  kept <- makeOxfordPlots(gb, resolution = 50, minPixels = 5)$data
  expect_equal(kept$start, c(100, 500))
  expect_identical(nrow(makeOxfordPlots(gb, resolution = 50, minPixels = 4)$data), 4L)
  expect_warning(empty <- makeOxfordPlots(gb, resolution = 50, minPixels = 100), "empty")
  expect_identical(nrow(empty$data), 0L)
  expect_no_error(ggplot2::ggplot_build(empty))
  expect_error(makeOxfordPlots(gb, minPixels = 1),     "resolution")
  expect_error(makeOxfordPlots(gb, resolution = 0),    "resolution")
  expect_error(makeOxfordPlots(gb, resolution = "a"),  "resolution")
  expect_error(makeOxfordPlots(gb, resolution = 50, minPixels = -1), "minPixels")
})

test_that("makeOxfordPlots keeps one point per pixel and per colour", {
  gb <- permutationVectorToGBreaks(c(1, 2, 3, -8, 5, 6, 7, -4), qsplit = c(3, 5))
  # A pixel of 20 bases: each point is in a pixel of its own.
  expect_identical(nrow(makeOxfordPlots(gb, type = "point", resolution = 50)$data), 8L)
  # A pixel of 250 bases: the points of the alignments that start at 100 and
  # 200 are in the same one, and so on.
  points <- makeOxfordPlots(gb, type = "point", resolution = 4)$data
  expect_lt(nrow(points), 8)
  pixel <- paste(points$strand, points$start %/% 250, points$query.start %/% 250)
  expect_false(any(duplicated(pixel)))
})

test_that("the simplified plot stays within one pixel of the complete plot", {
  # Simulations combined in one object, with gaps and widths changed at
  # random so that the alignments are on slightly different diagonals.
  set.seed(1)
  gb <- jitterGaps(combineObjects(loadSimulations(50)), max = 8)
  complete <- makeOxfordPlots(gb)$data
  for (resolution in c(100, 400, 1600)) {
    simplified <- makeOxfordPlots(gb, resolution = resolution)$data
    pixel <- max(sum(seqlengths(forceSeqLengths(gb))),
                 sum(seqlengths(forceSeqLengths(gb)$query))) / resolution
    # The lines of the simplified plot that pass at less than one pixel of
    # both ends of an alignment, measured along the query axis.
    near <- function(i) {
      slope <- (simplified$query.end - simplified$query.start) / pmax(simplified$end - simplified$start, 1)
      at    <- function(x) simplified$query.start + slope * (x - simplified$start)
      simplified$strand == complete$strand[i] &
        simplified$start <= complete$start[i] & simplified$end >= complete$end[i] &
        abs(at(complete$start[i]) - complete$query.start[i]) < pixel &
        abs(at(complete$end[i])   - complete$query.end[i])   < pixel
    }
    covered <- vapply(seq_len(nrow(complete)), \(i) any(near(i)), logical(1))
    expect_true(all(covered))
    expect_lte(nrow(simplified), nrow(complete))
  }
  # Fewer lines at lower resolutions
  expect_lt(nrow(makeOxfordPlots(gb, resolution = 100)$data), nrow(complete) / 2)
})
