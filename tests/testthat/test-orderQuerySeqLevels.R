test_that("orderQuerySeqLevels uses the midpoints of the target ranges", {
  # By their start, ctgA would come first; by their midpoint, ctgB does.
  gb       <- GRanges(c("chr1:101-1000:+", "chr1:401-600:+"))
  gb$query <- GRanges(c("ctgA:1-900",      "ctgB:1-200"))
  gb <- GBreaks(gb)
  expect_identical(orderQuerySeqLevels(gb), c(2L, 1L))
  DF <- S4Vectors::DataFrame(seqnames = seqnames(gb), start = start(gb), end = end(gb))
  expect_identical(orderQuerySeqLevels_DF_GR(DF, gb$query), c(2L, 1L))
})

test_that("orientQuerySeqLevels detects reverse-complemented sequences", {
  expect_identical(orientQuerySeqLevels(exampleColinear5), c(chrB = 1L))
  expect_identical(orientQuerySeqLevels(reverse(exampleColinear5, query = TRUE)), c(chrB = -1L))
  # A central inversion shorter than its flanks
  expect_identical(orientQuerySeqLevels(exampleInversion), c(chrB = 1L))
  expect_identical(orientQuerySeqLevels(reverse(exampleInversion, query = TRUE)), c(chrB = -1L))
})

test_that("orientQuerySeqLevels follows the flanks of inversions longer than them", {
  # Most aligned bases are on the plus strand, but the flanks are on the minus strand.
  gb <- permutationVectorToGBreaks(c(-5, 2, 3, 4, -1))
  expect_gt(sum(width(gb[strand(gb) == "+"])), sum(width(gb[strand(gb) == "-"])))
  expect_identical(orientQuerySeqLevels(gb), c(chrQ1 = -1L))
  expect_identical(orientQuerySeqLevels(reverse(gb, query = TRUE)), c(chrQ1 = 1L))
})

test_that("orientQuerySeqLevels orients each query sequence separately", {
  gb <- permutationVectorToGBreaks(c(1, 2, 3, -6, -5, -4), qsplit = c(3, 3))
  expect_identical(orientQuerySeqLevels(gb), c(chrQ1 = 1L, chrQ2 = -1L))
  gb <- permutationVectorToGBreaks(c(1, 2, 3, -6, -5, -4), tsplit = c(3, 3), qsplit = c(3, 3))
  expect_identical(orientQuerySeqLevels(gb), c(chrQ1 = 1L, chrQ2 = -1L))
  # A sequence with a single alignment is oriented by its strand.
  gb <- permutationVectorToGBreaks(c(1, 2, -3), qsplit = c(2, 1))
  expect_identical(orientQuerySeqLevels(gb), c(chrQ1 = 1L, chrQ2 = -1L))
  # Unoriented alignments are oriented by their order only.
  gb <- permutationVectorToGBreaks(c(-3, -2, -1))
  strand(gb) <- "*"
  expect_identical(orientQuerySeqLevels(gb), c(chrQ1 = -1L))
  # Empty object
  expect_identical(orientQuerySeqLevels(gb[0]), setNames(integer(0), character(0)))
})

test_that("orientQuerySeqLevels is robust to alignments on other target sequences", {
  # chrQ2 is aligned to chrT2 on the minus strand, and has two short spurious
  # alignments at the start of chrT1.
  gb <- permutationVectorToGBreaks(c(1:5, -(10:6)), tsplit = c(5, 5), qsplit = c(5, 5))
  noise <- GBreaks(
    target = GRanges("chrT1", IRanges(c(10, 60), width = 20), strand = "+", seqinfo = seqinfo(gb)),
    query  = GRanges("chrQ2", IRanges(c(10, 60), width = 20), seqinfo = seqinfo(gb$query)))
  gb <- c(gb, noise)
  # On the concatenated target genome, the covariance of chrQ2 would be positive.
  offset <- c(0, cumsum(as.numeric(seqlengths(gb))))[as.integer(seqnames(gb))]
  t <- offset + (start(gb) + end(gb)) / 2
  q <- (start(gb$query) + end(gb$query)) / 2
  w <- as.numeric(width(gb))
  i <- as.character(seqnames(gb$query)) == "chrQ2"
  expect_gt(cov.wt(cbind(t, q)[i, ], w[i])$cov[1, 2], 0)
  # Within each pair of sequences, the orientation is not changed by the noise.
  expect_identical(orientQuerySeqLevels(gb), c(chrQ1 = 1L, chrQ2 = -1L))
})
