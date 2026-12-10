# Inversions can not be determined without orientation.

test_that("unstranded objects have no inversions", {
  for (gb in list(exampleInversion, exampleNestedInversions, exampleDoubleInversion1,
                  exampleDoubleInversion2, exampleDoubleInversion3, exampleDoubleInversion4,
                  exampleTwinInversions)) {
    sv <- findSVs(unstrand(gb))
    expect_false(any(sv$type %in% c("Inv", "Twi", "Dbl", "Tpl")))
  }
})

test_that("a triplet with an unstranded range is not an inversion", {
  # Colinear, with an unstranded central range
  gb <- GBreaks(target = GRanges(c("chrA:100-190:+", "chrA:200-290:*", "chrA:300-390:+")),
                query  = GRanges(c("chrB:100-190",   "chrB:200-290",   "chrB:300-390")))
  expect_false(any(findSVs(gb)$type == "Inv"))
  # Inverted central range, with unstranded flanks
  strand(gb) <- c("*", "-", "*")
  expect_false(any(findSVs(gb)$type == "Inv"))
})

test_that("bridge regions do not create inversions and do not hide them", {
  gb <- withBridges(exampleColinear5)
  expect_true(any(strand(gb) == "*"))
  expect_length(findSVs(gb), 0)
  # Inversion of range 3, with bridges between ranges 1 and 2, and 4 and 5.
  gb <- withBridges(permutationVectorToGBreaks(c(1, 2, -3, 4, 5)))
  expect_equal(as.character(strand(gb)), c("+", "*", "+", "-", "+", "*", "+"))
  sv <- findSVs(gb)
  expect_equal(sv$name, "Inv a")
  expect_equal(as.character(sv$index), "4")
})

# Transpositions: unstranded ranges are tested in both directions (experimental).

test_that("transpositions in unstranded objects follow their definition", {
  for (gb in loadSimulations(60)) {
    gb <- unstrand(gb)
    tp <- transpositionPlaces(gb)
    b <- bruteTranslocations(gb)
    expect_equal(!is.na(tp$payload), b$tra)
    expect_equal(!is.na(tp$site), b$trs)
    # Moved ranges: after each tra flag, and between the two ranges of each
    # site on the query genome, in either direction.
    qs <- as.character(seqnames(gb$query))
    qrank <- ave(start(gb$query), qs, FUN = rank)
    sitePay <- sapply(which(b$trs), \(X) {
      k <- (qrank[X + 1] - qrank[X]) / 2
      which(qs == qs[X] & qrank == qrank[X] + k)
    })
    expected <- sort(unique(c(which(b$tra) + 1, unlist(sitePay))))
    sv <- findSVs(gb)
    expect_equal(unlist(as(sv$index[sv$type == "Tra"], "IntegerList")), expected)
  }
})

test_that("transpositions in unstranded objects do not depend on the orientation of the query", {
  for (gb in loadSimulations(40)) {
    rev <- reverse(gb, query = TRUE) |> sort(ignore.strand = TRUE)
    f1 <- transpositionPlaces(unstrand(gb))
    f2 <- transpositionPlaces(unstrand(rev))
    expect_equal(!is.na(f1$payload), !is.na(f2$payload))
    expect_equal(!is.na(f1$site),    !is.na(f2$site))
  }
})

test_that("documented example of the ambiguity of unstranded moves", {
  # Target X Y U A V, query X A Y U V
  gb <- unstrand(permutationVectorToGBreaks(c(1, 3, 4, 2, 5)))
  sv <- findSVs(gb)
  expect_equal(start(sv$index), 2:4)
  expect_true(all(sv$type == "Tra"))
  expect_true(all(is.na(sv$name)))
  expect_true(all(strand(sv) == "*"))
})

test_that("iterateSVs() does not fail on unstranded simulations", {
  for (gb in loadSimulations(20)) {
    expect_no_error(iterateSVs(unstrand(gb)))
  }
})

# Colinearity and pair classes of unstranded ranges (experimental): see also
# test-colinearity.R and test-flagPairs.R.

test_that("unstranded ranges are colinear when adjacent in either direction", {
  expect_equal(colinearWithNext(unstrand(exampleColinear3)),     c(TRUE, TRUE, FALSE))
  expect_equal(colinearWithNext(unstrand(exampleInversion)),     c(TRUE, TRUE, FALSE))
  expect_equal(colinearWithNext(unstrand(exampleTranslocation)), c(FALSE, FALSE, FALSE))
  # Alignments with their bridge regions
  expect_equal(colinearWithNext(withBridges(exampleColinear5)), c(rep(TRUE, 8), FALSE))
})

test_that("flagPairs() classifies pairs of unstranded ranges", {
  lv <- c("Col", "Inv", "Flp", "Scr", "Bnd")
  p <- flagPairs(unstrand(exampleColinear3))$pairs
  expect_equal(levels(p), lv)
  expect_equal(as.character(p), c("Col", "Col", "Bnd"))
  expect_equal(as.character(flagPairs(unstrand(exampleInversion))$pairs),     c("Col", "Col", "Bnd"))
  expect_equal(as.character(flagPairs(unstrand(exampleTranslocation))$pairs), c("Scr", "Scr", "Bnd"))
  # Alignments with their bridge regions
  p <- flagPairs(withBridges(exampleColinear5))$pairs
  expect_equal(levels(p), lv)
  expect_equal(as.character(p), c(rep("Col", 8), "Bnd"))
})

test_that("flagPairs() leaves undetermined pairs as NA", {
  # On the query, the unstranded range comes before the plus-strand one: an
  # inversion or a flip, depending on its unknown orientation.
  gb <- GBreaks(target = GRanges(c("chrA:100-190:+", "chrA:200-290:*")),
                query  = GRanges(c("chrB:200-290",   "chrB:100-190")))
  p <- flagPairs(gb, details = TRUE)
  expect_equal(levels(p$pairs), c("Col", "Inv", "Flp", "Scr", "Bnd"))
  expect_equal(as.character(p$pairs), c(NA, "Bnd"))
  expect_equal(p$pairsPattern, c(NA_character_, NA_character_))
})
