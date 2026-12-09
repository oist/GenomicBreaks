# Colinear pairs are the windows of two ranges that read "X Y" or "y x".

test_that("colinear pairs are the Col pairs of flagPairs()", {
  sims <- loadSimulations(30)
  # Stranded, unstranded, and with unstranded bridges (see combineObjects())
  for (gb in list(combineObjects(sims), combineObjects(lapply(sims[1:10], unstrand)),
                  combineObjects(lapply(sims[1:10], \(g) withBridges(adjacent(g)))))) {
    expect_equal(flagColinearAlignments(gb)$colinear, flagPairs(gb)$pairs %in% "Col")
    expect_gt(sum(flagColinearAlignments(gb)$colinear), 10)
  }
})

test_that("details = TRUE names the colinear windows", {
  expect_equal(flagColinearAlignments(exampleColinear3, details = TRUE)$colinearArrangement,
               c("X Y", "X Y", NA))
  gb2 <- exampleColinear3 |> reverse() |> sort(ignore.strand = TRUE)
  expect_equal(flagColinearAlignments(gb2, details = TRUE)$colinearArrangement,
               c("y x", "y x", NA))
  expect_null(flagColinearAlignments(exampleColinear3)$colinearArrangement)
})

test_that("the strand of the query ranges is ignored", {
  set.seed(1)
  all4 <- concatenateArrangements(allSignedArrangements(4))
  expect_identical(flagColinearAlignments(randomQueryStrands(all4))$colinear,
                   flagColinearAlignments(all4)$colinear)
})

test_that("a range on the * strand is read on each strand", {
  pair <- function(strands, query)
    GBreaks(target = GRanges(paste0(c("chrA:100-190:", "chrA:200-290:"), strands)),
            query  = GRanges(paste0("chrB:", query)))
  forward <- c("100-190", "200-290")
  reverse <- c("200-290", "100-190")
  colinear <- function(gb) flagColinearAlignments(gb)$colinear[1]
  expect_true (colinear(pair(c("+", "*"), forward)))
  expect_false(colinear(pair(c("+", "*"), reverse)))
  expect_true (colinear(pair(c("*", "-"), reverse)))
  expect_false(colinear(pair(c("*", "-"), forward)))
  expect_false(colinear(pair(c("*", "+"), reverse)))
  expect_true (colinear(pair(c("*", "*"), forward)))
  expect_true (colinear(pair(c("*", "*"), reverse)))
})

test_that("flagAll() gives colinearity the precedence when adjacency is ambiguous", {
  # The query ranges of ranges 2 and 3 overlap, and both immediately precede
  # the query range of range 1: on the minus strand, ranges 1 and 2 are
  # colinear, and ranges 1 2 3 are a payload region.
  gb <- GBreaks(target = GRanges(c("chrA:100-190:-", "chrA:200-290:-", "chrA:300-390:-")),
                query  = GRanges(c("chrB:210-300",   "chrB:50-190",    "chrB:100-200")))
  expect_true(flagColinearAlignments(gb)$colinear[1])
  expect_true(as.vector(flagTranslocations(gb)$tra)[1])
  expect_equal(flagAll(gb)$flag, c("Col", NA, NA))
})

test_that("unsorted objects are refused", {
  expect_error(flagColinearAlignments(exampleColinear3[c(2, 1, 3)]), "non-sorted")
})
