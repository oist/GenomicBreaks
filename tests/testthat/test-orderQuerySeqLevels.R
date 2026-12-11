test_that("orderQuerySeqLevels uses the midpoints of the target ranges", {
  # By their start, ctgA would come first; by their midpoint, ctgB does.
  gb       <- GRanges(c("chr1:101-1000:+", "chr1:401-600:+"))
  gb$query <- GRanges(c("ctgA:1-900",      "ctgB:1-200"))
  gb <- GBreaks(gb)
  expect_identical(orderQuerySeqLevels(gb), c(2L, 1L))
  DF <- S4Vectors::DataFrame(seqnames = seqnames(gb), start = start(gb), end = end(gb))
  expect_identical(orderQuerySeqLevels_DF_GR(DF, gb$query), c(2L, 1L))
})
