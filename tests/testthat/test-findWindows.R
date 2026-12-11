# findWindows(), checked against bruteWindows(), a direct implementation of
# its definition, and bruteWindowSV(), for the ranges and the junctions.

listed   <- structuralVariantPatterns()
patterns <- as.list(listed$permutation)
all30    <- concatenatePatterns(patterns)
otherReading <- function(gb) reverse(gb, query = TRUE) |> sort(ignore.strand = TRUE)

# The stored simulations in one object (they share no sequence), as they are
# and coalesced
simsRaw <- combineObjects(loadSimulations())
sims    <- coalesce_contigs(simsRaw)

describe <- function(w) paste(start(w$index) - 1L, width(w$index) + 2L, w$pattern, strand(w))
describeBrute <- function(b) paste(b$start, b$width, b$pattern, b$strand)

test_that("the windows follow their definition", {
  for (gb in list(sims, simsRaw, all30, otherReading(all30), exampleNestedInversions,
                  exampleDoubleInversion1, exampleTranslocation, exampleColinear3)) {
    w <- findWindows(gb)
    expect_equal(describe(w), describeBrute(bruteWindows(gb)))
  }
  # The test is not void: windows on both strands, on the list and not.
  w <- findWindows(sims)
  expect_gt(length(w), 50)
  expect_gt(sum(strand(w) == "-"), 5)
  expect_gt(sum(is.na(w$name)), 10)
  expect_gt(sum(width(w$index) > 2), 3)
})

test_that("the ranges and the junctions of the windows follow their definition", {
  set.seed(1)
  paste1 <- function(grl) vapply(as.list(grl), \(g) paste(as.character(g), collapse = " "), "")
  for (gb in list(sims, jitterGaps(all30), adjacent(all30), otherReading(jitterGaps(all30)))) {
    w <- findWindows(gb)
    b <- lapply(seq_along(w), \(k) bruteWindowSV(gb, start(w$index)[k] - 1, width(w$index)[k] + 2))
    expect_equal(as.character(granges(w), ignore.strand = TRUE), vapply(b, `[[`, "", "target"))
    expect_equal(as.character(w$query), vapply(b, `[[`, "", "query"))
    expect_equal(paste1(w$tbreaks), vapply(b, \(x) paste(x$tbreaks, collapse = " "), ""))
    expect_equal(paste1(w$qbreaks), vapply(b, \(x) paste(x$qbreaks, collapse = " "), ""))
    expect_equal(score(w), width(w))
    expect_type(score(w), "integer")
  }
})

test_that("each pattern of the list is found with its name, in both readings", {
  for (k in seq_along(patterns)) {
    v <- patterns[[k]]
    for (reading in list(v, otherStrandReading(v))) {
      w <- findWindows(permutationVectorToGBreaks(reading))
      expect_length(w, 1)
      expect_equal(w$pattern, listed$pattern[k])
      expect_equal(w$name, listed$name[k])
      expect_equal(as.character(strand(w)), if (reading[1] > 0) "+" else "-")
      expect_equal(c(start(w$index), end(w$index)), c(2, length(v) - 1))
    }
  }
  # In the object that holds them all, every one is found once.
  w <- findWindows(all30)
  expect_equal(sort(w$name), sort(listed$name))
  expect_equal(sort(findWindows(otherReading(all30))$name), sort(listed$name))
})

test_that("the names of the patterns are the same on the other strand", {
  for (v in patterns)
    expect_equal(otherStrandName(patternName(v)), patternName(otherStrandReading(v)))
  expect_equal(otherStrandName(c("y A x", "X a Y", "y a c B x")), c("X a Y", "y A x", "X b C A Y"))
})

test_that("the windows with a name are those in which findSVs() finds inversions", {
  for (gb in list(sims, all30, otherReading(all30), jitterGaps(all30))) {
    w   <- findWindows(gb)
    sv  <- findSVs(gb)
    inv <- sv[sv$type == "Inv"]
    # Windows are on the strand of their flanks, inversions on the other one.
    flanks <- c("+" = "-", "-" = "+")[as.character(strand(inv))]
    expect_setequal(unique(paste(start(inv$index), end(inv$index), inv$name, flanks)),
                    paste(start(w$index), end(w$index), w$name, strand(w))[!is.na(w$name)])
  }
  # Two windows share a flank at most.
  w <- findWindows(sims)
  first <- start(w$index) - 1L
  last  <- end(w$index) + 1L
  expect_true(all(first[-1] >= last[-length(w)]))
})

test_that("patterns that are not in the list are found", {
  # Three neighbouring inversions: no pattern of findSVs()
  gb <- permutationVectorToGBreaks(c(1, -2, -3, -4, 5))
  expect_length(findSVs(gb), 0)
  w <- findWindows(gb)
  expect_equal(w$pattern, "X a b c Y")
  expect_true(is.na(w$name))
  expect_equal(as.character(granges(w)), "chrT1:200-489:+")
  expect_equal(as.character(w$query), "chrQ1:200-489")
  expect_equal(as.character(w$tbreaks[[1]]),
               c("chrT1:190-199", "chrT1:290-299", "chrT1:390-399", "chrT1:490-499"))
  expect_equal(as.character(w$index), "2-4")
  # The same on the other strand of the query genome
  w <- findWindows(otherReading(gb))
  expect_equal(w$pattern, "X a b c Y")
  expect_equal(as.character(strand(w)), "-")
  # Two exchanged neighbours: a window that findSVs() explains by a transposition
  gb <- permutationVectorToGBreaks(c(1, 3, 2, 4))
  w <- findWindows(gb)
  expect_equal(w$pattern, "X B A Y")
  expect_true(is.na(w$name))
  expect_equal(findSVs(gb)$name, "Tra B A")
  expect_equal(as.character(granges(w)), as.character(granges(findSVs(gb))))
})

test_that("windows that contain a smaller one are found once it is removed", {
  w <- findWindows(exampleNestedInversions)
  expect_equal(as.character(granges(w)), "chrA:300-390:-")
  expect_equal(w$pattern, "X a Y")
  outer <- findWindows(removeSVs(exampleNestedInversions, w))
  expect_equal(as.character(granges(outer)), "chrA:200-490:+")
  expect_equal(outer$pattern, "X a Y")
  expect_length(findWindows(removeSVs(removeSVs(exampleNestedInversions, w), outer)), 0)
  # Two windows that share a flank are both found, not the window that
  # holds them.
  gb <- permutationVectorToGBreaks(c(1, -2, 3, -4, 5))
  w <- findWindows(gb)
  expect_equal(w$pattern, c("X a Y", "X a Y"))
  expect_equal(as.character(w$index), c("2", "4"))
  # removeSVs() takes the windows like the structural variants.
  expect_length(removeSVs(all30, findWindows(all30)), 1)
})

test_that("windows that contain colinear neighbours are not reported", {
  expect_length(findWindows(exampleColinear3), 0)
  # An inverted range in two colinear alignments (X b a Y)
  gb <- permutationVectorToGBreaks(c(1, -3, -2, 4))
  expect_length(findWindows(gb), 0)
  w <- findWindows(coalesce_contigs(gb))
  expect_equal(w$pattern, "X a Y")
  expect_equal(as.character(granges(w)), "chrT1:200-389:+")
})

test_that("ranges farther apart than tol are not consecutive", {
  # The gaps of exampleInversion have 19 and 9 bases on each genome.
  expect_length(findWindows(exampleInversion), 1)
  expect_length(findWindows(exampleInversion, tol = 19), 1)
  expect_length(findWindows(exampleInversion, tol = 18), 0)
  expect_equal(describe(findWindows(sims, tol = 10)), describe(findWindows(sims)))
  expect_length(findWindows(sims, tol = 9), 0)
})

test_that("the windows are the same when the genomes are swapped", {
  breaks <- function(grl) vapply(as.list(grl), \(g) paste(as.character(g), collapse = " "), "")
  for (gb in list(sims, all30, otherReading(all30))) {
    w <- findWindows(gb)
    s <- findWindows(swap(gb, sort = TRUE))
    expect_setequal(paste(as.character(unstrand(granges(s))), as.character(s$query), strand(s),
                          s$pattern, breaks(s$tbreaks), breaks(s$qbreaks)),
                    paste(as.character(w$query), as.character(unstrand(granges(w))), strand(w),
                          swappedPattern(w$pattern, strand(w)), breaks(w$qbreaks), breaks(w$tbreaks)))
  }
  # A window on the minus strand is read from its other end in the swapped
  # object.
  gb <- otherReading(permutationVectorToGBreaks(c(1, 3, -2, 4)))
  expect_equal(findWindows(gb)$pattern, "X b A Y")
  expect_equal(findWindows(swap(gb, sort = TRUE))$pattern, "X b A Y")
  expect_equal(findWindows(swap(permutationVectorToGBreaks(c(1, 3, -2, 4)), sort = TRUE))$pattern, "X B a Y")
})

test_that("the largest number of central ranges limits the windows", {
  v  <- tripleInversionPatterns[["X b c d a Y"]]
  gb <- permutationVectorToGBreaks(v)
  expect_length(findWindows(gb, maxCentral = 4), 1)
  expect_length(findWindows(gb, maxCentral = 3), 0)
  for (bad in list(0, 24, NA, "a", c(1, 2)))
    expect_error(findWindows(gb, maxCentral = bad), "maxCentral")
})

test_that("objects without window give empty results with the same columns", {
  columns <- c("query", "score", "pattern", "name", "tbreaks", "qbreaks", "index")
  for (gb in list(exampleColinear3, exampleColinear3[1], exampleColinear3[0], exampleInversion[1:2])) {
    w <- findWindows(gb)
    expect_s4_class(w, "GBreaks")
    expect_length(w, 0)
    expect_equal(names(mcols(w)), columns)
    expect_type(w$pattern, "character")
    expect_s4_class(w$tbreaks, "GRangesList")
  }
  expect_equal(names(mcols(findWindows(exampleInversion))), columns)
})

test_that("ranges on the * strand are in no window, and unsorted objects are refused", {
  gb <- exampleInversion
  strand(gb)[2] <- "*"
  expect_length(findWindows(gb), 0)
  expect_error(findWindows(rev(exampleInversion)), "sorted")
})
