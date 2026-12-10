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
  # Whatever the other pairs of the object: here a pair of stranded ranges
  # has the name that the first pair has when its unstranded range is read on
  # the plus strand ("Y X").  Found on a real alignment where one range in
  # ten was unstranded: the two readings were compared as sets.
  other <- GBreaks(target = GRanges(c("chrC:100-190:+", "chrC:200-290:+")),
                   query  = GRanges(c("chrD:200-290",   "chrD:100-190")))
  both <- suppressWarnings(c(gb, other))
  p <- flagPairs(both, details = TRUE)
  expect_equal(as.character(p$pairs), c(NA, "Bnd", "Flp", "Bnd"))
  expect_equal(p$pairsPattern, c(NA, NA, "Y X", NA))
})

test_that("the classes of pairs with unstranded ranges are those of the help page", {
  # Col when adjacent in an order compatible with colinearity, Scr when not
  # adjacent, NA otherwise; never Inv or Flp.  All signed permutations of 4
  # ranges, with ranges unstranded at random.
  set.seed(1)
  gb <- concatenatePatterns(allSignedPermutations(4))
  stranded <- as.character(flagPairs(gb)$pairs)
  unstrandedRange <- sample(c(TRUE, FALSE), length(gb), replace = TRUE, prob = c(0.2, 0.8))
  strand(gb)[unstrandedRange] <- "*"
  classes <- as.character(flagPairs(gb)$pairs)
  withUnstranded <- unstrandedRange | c(unstrandedRange[-1], FALSE)
  expect_true(all(classes[withUnstranded] %in% c("Col", "Scr", "Bnd", NA)))
  expect_gt(sum(is.na(classes[withUnstranded])), 50)
  # The other pairs keep their class, and adjacency does not depend on strand.
  expect_equal(classes[!withUnstranded], stranded[!withUnstranded])
  expect_equal(classes %in% c("Scr", "Bnd"), stranded %in% c("Scr", "Bnd"))
})
