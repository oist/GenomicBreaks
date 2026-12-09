same <- function(a, b) {
  expect_equal(as.character(granges(a)), as.character(granges(b)))
  expect_equal(as.character(a$query),    as.character(b$query))
}

test_that("coalesce_contigs() coalesces over mapped regions", {
  # Bridge regions of width 9
  same(coalesce_contigs(withBridges(exampleColinear5)), coalesce_contigs(exampleColinear5))
  # Bridge regions of width zero on both genomes
  same(coalesce_contigs(withBridges(exampleColinear3)), coalesce_contigs(exampleColinear3))
  # Two colinear runs per strand around an inversion
  gb <- permutationVectorToGBreaks(c(1, 2, -4, -3, 5, 6))
  same(coalesce_contigs(withBridges(gb)), coalesce_contigs(gb))
  expect_length(coalesce_contigs(gb), 3)
})

test_that("a mapped region of width zero on one genome is absorbed", {
  # The target genome has an unaligned region (for instance a new intron)
  # between two alignments that are adjacent on the query genome.
  gb <- GBreaks(target = GRanges(c("chrA:100-189:+", "chrA:190-199:*", "chrA:200-289:+")),
                query  = GRanges(c("chrB:100-189",   "chrB:190-189",   "chrB:190-279")))
  coa <- coalesce_contigs(gb)
  expect_equal(as.character(granges(coa)), "chrA:100-289:+")
  expect_equal(as.character(coa$query),    "chrB:100-279")
})

test_that("mapped regions outside of coalesced ranges are kept", {
  gb <- exampleColinear3
  extra <- GBreaks(target = GRanges("chrA:450-460:*"), query = GRanges("chrB:500-510"))
  seqinfo(extra) <- seqinfo(gb)
  seqinfo(extra$query) <- seqinfo(gb$query)
  coa <- coalesce_contigs(c(gb, extra))
  expect_equal(as.character(granges(coa)), c("chrA:100-400:+", "chrA:450-460:*"))
  expect_equal(score(coa), width(coa))
})

test_that("objects where all ranges are unstranded are coalesced", {
  expect_length(coalesce_contigs(unstrand(exampleColinear3)), 1)
  expect_length(coalesce_contigs(unstrand(exampleInversion)), 1)
})

test_that("coalesce_contigs() follows the definition", {
  set.seed(1)
  sims <- loadSimulations(60)
  all4 <- concatenateArrangements(allSignedArrangements(4))
  stranded <- combineObjects(c(sims, lapply(sims[1:4], \(gb) withStrandedBridges(adjacent(gb))),
                               list(all4, jitterGaps(all4), exampleGenomicBreaks)))
  unstranded <- combineObjects(c(lapply(sims, unstrand), list(unstrand(all4), unstrand(jitterGaps(all4)))))
  for (gb in list(stranded, unstranded)) for (tol in c(Inf, 15)) {
    coa <- coalesce_contigs(gb, tol = tol)
    exp <- bruteCoalesce(gb, tol = tol)
    expect_equal(as.character(granges(coa)), as.character(granges(exp)))
    expect_equal(as.character(coa$query),    as.character(exp$query))
    expect_equal(score(coa), score(exp))
    # Colinear ranges were merged
    expect_lt(length(coa), 0.9 * length(gb))
  }
})

test_that("the strand of the query ranges is ignored", {
  set.seed(1)
  all4 <- concatenateArrangements(allSignedArrangements(4))
  expect_identical(coalesce_contigs(randomQueryStrands(all4)), coalesce_contigs(all4))
  gb <- GBreaks(target = GRanges(c("chrA:100-190:+", "chrA:201-300:+")),
                query  = GRanges(c("chrB:100-190:-", "chrB:201-300:+")))
  expect_equal(as.character(coalesce_contigs(gb)$query), "chrB:100-300")
})

test_that("ranges that overlap without being colinear are kept apart", {
  # Overlapping query ranges, far apart on the target
  gb <- GBreaks(target = GRanges(c("chrA:100-200:+", "chrA:5000-5150:+")),
                query  = GRanges(c("chrB:100-200",   "chrB:150-300")))
  expect_equal(as.character(coalesce_contigs(gb)$query), c("chrB:100-200", "chrB:150-300"))
  # Overlapping target ranges, in reverse order on the query, followed by a
  # range that is colinear with the second one
  gb <- GBreaks(target = GRanges(c("chrA:100-200:+", "chrA:150-300:+", "chrA:400-500:+")),
                query  = GRanges(c("chrB:5000-5100", "chrB:100-250",   "chrB:300-400")))
  coa <- coalesce_contigs(gb)
  expect_equal(as.character(granges(coa)), c("chrA:100-200:+", "chrA:150-500:+"))
  expect_equal(as.character(coa$query),    c("chrB:5000-5100", "chrB:100-400"))
})
