# transpositionPlaces(), the internal function that finds the payload regions
# and the sites of transpositions for findSVs(), checked against
# bruteTranslocations(), a direct implementation of the definitions.

places <- function(gb, tol = Inf) {
  tp <- transpositionPlaces(gb, tol)
  list(tra = !is.na(tp$payload), trs = !is.na(tp$site))
}

test_that("transpositionPlaces() follows the definitions", {
  ntra <- ntrs <- 0
  for (gb in loadSimulations()) {
    f <- places(gb)
    b <- bruteTranslocations(gb)
    expect_equal(f$tra, b$tra)
    expect_equal(f$trs, b$trs)
    ntra <- ntra + sum(b$tra); ntrs <- ntrs + sum(b$trs)
  }
  # The test is not void
  expect_gt(ntra, 0)
  expect_gt(ntrs, 0)
})

test_that("a move along one sequence is seen at its payload region and at its site", {
  # Target X Y U A V, query X A Y U V: range 4 moved; payload region 3 4 5
  # and site 1 2.
  gb <- permutationVectorToGBreaks(c(1, 3, 4, 2, 5))
  tp <- transpositionPlaces(gb)
  expect_equal(tp$payload, c(NA, NA, 4L, NA, NA))
  expect_equal(tp$site,    c(4L, NA, NA, NA, NA))
  # The same on the other strand of the query genome
  tp <- transpositionPlaces(reverse(gb, query = TRUE) |> sort(ignore.strand = TRUE))
  expect_equal(tp$payload, c(NA, NA, 4L, NA, NA))
  expect_equal(tp$site,    c(4L, NA, NA, NA, NA))
})

test_that("a move seen in one genome only is seen once", {
  # The moved range is alone on its query sequence, so that only the target
  # genome shows a context for it; in the swapped object, only the query
  # genome does.
  f <- places(exampleTranslocation)
  expect_equal(f$tra, c(TRUE,  FALSE, FALSE))
  expect_equal(f$trs, c(FALSE, FALSE, FALSE))
  f <- places(swap(exampleTranslocation, sort = TRUE))
  expect_equal(f$tra, c(FALSE, FALSE, FALSE))
  expect_equal(f$trs, c(TRUE,  FALSE, FALSE))
})

test_that("tol limits the distances between adjacent ranges", {
  # exampleTranslocation: U and V are 100 bases apart on the query genome;
  # in the swapped object, X and Y are 100 bases apart on the target genome.
  expect_true (places(exampleTranslocation, tol = 100)$tra[1])
  expect_false(places(exampleTranslocation, tol =  99)$tra[1])
  sw <- swap(exampleTranslocation, sort = TRUE)
  expect_true (places(sw, tol = 100)$trs[1])
  expect_false(places(sw, tol =  99)$trs[1])

  # Target X Y U A V, query X A Y U V, all gaps of 10 bases.  Narrowing A on
  # one genome widens one of its gaps to 60 bases, which only affects the
  # place for which A must be adjacent to its neighbours on that genome.
  gb <- permutationVectorToGBreaks(c(1, 3, 4, 2, 5))
  narrowQ <- gb; narrowQ$query[4] <- resize(narrowQ$query[4], 40)
  narrowT <- gb; ranges(narrowT)[4] <- resize(ranges(narrowT)[4], 40)
  seen <- function(x, tol) {
    f <- places(x, tol = tol)
    c(tra = f$tra[3], trs = f$trs[1])
  }
  expect_equal(seen(narrowQ, 60), c(tra = TRUE,  trs = TRUE))
  expect_equal(seen(narrowQ, 59), c(tra = TRUE,  trs = FALSE))
  expect_equal(seen(narrowT, 60), c(tra = TRUE,  trs = TRUE))
  expect_equal(seen(narrowT, 59), c(tra = FALSE, trs = TRUE))

  # In the simulations, all gaps between consecutive blocks are 10 bases.
  for (gb in loadSimulations(20)) {
    expect_equal(transpositionPlaces(gb, tol = 10), transpositionPlaces(gb))
    f <- places(gb, tol = 9)
    expect_false(any(f$tra) || any(f$trs))
  }
})

test_that("inversions and colinear ranges are not seen as moved", {
  for (gb in list(exampleColinear3, exampleInversion, exampleDoubleInversion1,
                  exampleTwinInversions)) {
    f <- places(gb)
    expect_false(any(f$tra))
    expect_false(any(f$trs))
  }
})

test_that("short objects return columns of the right length", {
  for (n in 0:2) {
    tp <- transpositionPlaces(exampleTranslocation[seq_len(n)])
    expect_equal(nrow(tp), n)
    expect_equal(names(tp), c("payload", "site"))
  }
})

test_that("the moved ranges are those between the ranges of the sites on the query", {
  for (gb in loadSimulations(50)) {
    b <- bruteTranslocations(gb)
    # Moved range of each site: the range between X and Y on the query
    qs <- as.character(seqnames(gb$query))
    qrank <- ave(start(gb$query), qs, FUN = rank)
    step <- ifelse(as.character(strand(gb)) == "-", -1, 1)
    sitePay <- sapply(which(b$trs), \(X) which(qs == qs[X] & qrank == qrank[X] + step[X]))
    tp <- transpositionPlaces(gb)
    expect_equal(tp$site[which(b$trs)], as.integer(unlist(sitePay)))
    expect_equal(tp$payload[which(b$tra)], which(b$tra) + 1L)
  }
})

test_that("the strand of the query ranges is ignored", {
  set.seed(1)
  gb <- combineObjects(loadSimulations(60))
  a <- transpositionPlaces(gb)
  b <- transpositionPlaces(randomQueryStrands(gb))
  expect_identical(a, b)
  expect_gt(sum(!is.na(a$payload)) + sum(!is.na(a$site)), 10)
})

test_that("removing a transposition restores colinearity", {
  # Target X Y U A V, query X A Y U V: A is seen at both places.
  gb <- permutationVectorToGBreaks(c(1, 3, 4, 2, 5))
  sv <- findSVs(gb)
  expect_equal(as.character(sv$index), "4")
  expect_length(removeSVs(gb, sv), 1)
  # Swapped example: only the site is seen.
  sw <- swap(exampleTranslocation, sort = TRUE)
  rm <- removeSVs(sw, findSVs(sw))
  expect_length(rm, 1)
  expect_equal(as.character(rm$query), "chrA:100-400")
  # Original example: only the payload region is seen.
  expect_length(removeSVs(exampleTranslocation, findSVs(exampleTranslocation)), 1)
})
