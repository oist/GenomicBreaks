# The generic arrangement matcher, checked against the hand-written patterns
# of flagDoubleInversions().

doubleArrangements <- list(c(1, 4, -2, -3, 5),   # X b c A Y
                           c(1, -3, -4, 2, 5))   # X C a b Y

sameAsDouble <- function(gb)
  expect_equal(!is.na(flagArrangements(gb, doubleArrangements)),
               as.vector(flagDoubleInversions(gb)$Dbl))

test_that("arrangements are named and read on the other strand", {
  expect_equal(arrangementName(c(1, 4, -2, -3, 5)), "X b c A Y")
  expect_equal(otherStrandArrangement(c(1, 4, -2, -3, 5)), c(-5, -2, 4, 3, -1))
  expect_equal(arrangementName(otherStrandArrangement(c(1, 4, -2, -3, 5))), "y a C B x")
})

test_that("the matcher finds the bundled double inversions", {
  for (gb in list(exampleDoubleInversion1, exampleDoubleInversion2,
                  exampleDoubleInversion3, exampleDoubleInversion4)) {
    sameAsDouble(gb)
    expect_equal(which(!is.na(flagArrangements(gb, doubleArrangements))), 1)
  }
  expect_equal(flagArrangements(exampleDoubleInversion1, doubleArrangements)[1], "X b c A Y")
  expect_equal(flagArrangements(exampleDoubleInversion4, doubleArrangements)[1], "y a C B x")
})

test_that("the matcher gives the same flags as flagDoubleInversions()", {
  for (gb in list(exampleColinear5, exampleInversion5uncollapsed, exampleNestedInversions,
                  exampleClownInversion, exampleTwinInversions, exampleTranslocation,
                  exampleInversionBader2001, exampleInversionBergeron2005b))
    sameAsDouble(gb)
  sims <- loadSimulations(60)
  for (gb in sims) sameAsDouble(gb)
  for (gb in sims[1:20]) sameAsDouble(unstrand(gb))
  for (gb in sims[1:10]) sameAsDouble(withBridges(adjacent(gb)))
  set.seed(1)
  for (i in 1:60) sameAsDouble(permutationVectorToGBreaks(sample(5) * sample(c(-1, 1), 5, TRUE)))
})

test_that("tol limits the gaps on both genomes", {
  # Gaps of 10 bases between consecutive blocks on both genomes
  gb <- permutationVectorToGBreaks(c(1, 4, -2, -3, 5))
  expect_true (!is.na(flagArrangements(gb, doubleArrangements, tol = 10)[1]))
  expect_false(!is.na(flagArrangements(gb, doubleArrangements, tol =  9)[1]))
})

test_that("short objects return a vector of the right length", {
  for (n in 0:4)
    expect_length(flagArrangements(exampleDoubleInversion1[seq_len(n)], doubleArrangements), n)
})
