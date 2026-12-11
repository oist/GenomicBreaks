# Blocks of permutationVectorToGBreaks() objects are 90 bases wide every 100
# bases: widening them by 10 bases makes them adjacent, so that the breakpoint
# regions have a width of zero.
closeGaps <- function(gb) {
  end(gb) <- end(gb) + 10L
  q <- gb$query
  end(q) <- end(q) + 10L
  gb$query <- q
  gb
}

test_that("breakpointsInInversions() counts the breakpoints of nested and overlapping inversions", {
  # Nested inversions: the inner one is found first.
  sv <- iterateSVs(exampleNestedInversions)
  expect_identical(sv$iteration, c(1L, 2L))
  expect_identical(breakpointsInInversions(sv), c(2L, 0L))
  expect_identical(breakpointsInInversions(sv, query = TRUE), c(2L, 0L))
  # Overlapping inversions: one breakpoint of each falls in the other.
  dbl <- findSVs(exampleDoubleInversion1)
  expect_identical(breakpointsInInversions(dbl), c(1L, 1L))
  expect_identical(breakpointsInInversions(dbl, query = TRUE), c(1L, 1L))
  # Neighbouring inversions share a region at the border of each, and a
  # single inversion has nothing to fall in.
  twin <- findSVs(permutationVectorToGBreaks(c(1, -2, -3, 4)))
  expect_identical(twin$name, c("Twi a b", "Twi a b"))
  expect_identical(breakpointsInInversions(twin), c(0L, 0L))
  expect_identical(breakpointsInInversions(twin, query = TRUE), c(0L, 0L))
  expect_identical(breakpointsInInversions(findSVs(exampleInversion)), 0L)
  # No structural variant
  expect_identical(breakpointsInInversions(findSVs(exampleColinear3)), integer(0))
})

test_that("breakpointsInInversions() handles breakpoint regions of width zero", {
  # Nested: 1 -4 3 -2 5 is the inversion of 2 3 4, then of 3.
  gb <- closeGaps(permutationVectorToGBreaks(c(1, -4, 3, -2, 5)))
  sv <- iterateSVs(gb)
  expect_true(all(width(unlist(sv$tbreaks)) == 0))
  expect_true(all(width(unlist(sv$qbreaks)) == 0))
  expect_identical(breakpointsInInversions(sv), c(2L, 0L))
  expect_identical(breakpointsInInversions(sv, query = TRUE), c(2L, 0L))
  # Twins: the shared junction is at the border of both inversions.
  twin <- findSVs(closeGaps(permutationVectorToGBreaks(c(1, -2, -3, 4))))
  expect_true(all(width(unlist(twin$tbreaks)) == 0))
  expect_identical(breakpointsInInversions(twin), c(0L, 0L))
  expect_identical(breakpointsInInversions(twin, query = TRUE), c(0L, 0L))
})

test_that("breakpointsInInversions() counts once a region that lies in several inversions", {
  # 1 -6 3 -4 5 -2 7: inversion of 2 to 6, then of 3 to 5, then of 4.
  sv <- iterateSVs(permutationVectorToGBreaks(c(1, -6, 3, -4, 5, -2, 7)))
  expect_identical(as.character(sv$type), c("Inv", "Inv", "Inv"))
  expect_identical(sv$iteration, 1:3)
  # The innermost inversion is in two others, the middle one in one.
  expect_identical(breakpointsInInversions(sv), c(2L, 2L, 0L))
  expect_identical(breakpointsInInversions(sv, query = TRUE), c(2L, 2L, 0L))
  # The result does not depend on the order of the structural variants.
  expect_identical(breakpointsInInversions(sv[3:1]), c(0L, 2L, 2L))
})

test_that("breakpointsInInversions() also counts the breakpoints of other structural variants", {
  # 1 -5 -3 -4 -2 6: 3 and 4 exchanged, inside the inversion of 2 to 5.  The
  # exchange of neighbours (Tra B A) has the three junctions of its window.
  sv <- iterateSVs(permutationVectorToGBreaks(c(1, -5, -3, -4, -2, 6)))
  expect_identical(sv$name, c("Tra B A", "Inv a"))
  expect_identical(lengths(sv$tbreaks), c(3L, 2L))
  expect_identical(breakpointsInInversions(sv), c(3L, 0L))
  # Only inversions count as containers: nothing falls in a transposition.
  tra <- findSVs(exampleTranslocation)
  expect_identical(breakpointsInInversions(tra), 0L)
})
