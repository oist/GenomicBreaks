# Classes of the pairs of consecutive ranges: flagPairs() and the internal
# classifyPairs() (R/flagPairs.R).  Colinearity, which is the class `Col`, is
# tested in test-colinearity.R.

test_that("pairs of the man page examples", {
  expect_equal(as.character(flagPairs(exampleInversion)$pairs),     c("Inv", "Inv", "Bnd"))
  expect_equal(as.character(flagPairs(exampleTranslocation)$pairs), c("Scr", "Scr", "Bnd"))
})

test_that("range 1 is seen when testing query adjacency", {
  # Range 1 lies on the query between ranges 2 and 3.
  gb <- GBreaks(target = GRanges(c("chrA:1-50:+", "chrA:100-110:+", "chrA:120-130:-", "chrA:140-150:+")),
                query  = GRanges(c("chrB:112-118", "chrB:100-110",  "chrB:120-130",   "chrB:140-150")))
  expect_equal(as.character(flagPairs(gb)$pairs), c("Flp", "Scr", "Inv", "Bnd"))
  # Ranges 4 and 5 of the Garg et al. (2019) example are separated by range 1
  # on the query.
  expect_equal(as.character(flagPairs(exampleInversionGarg2019)$pairs)[4], "Scr")
})

test_that("pairs follow the definition", {
  # Classes of the windows of two ranges, written out independently of the
  # table of the package
  classOf <- c("X Y" = "Col", "y x" = "Col",
               "X y" = "Inv", "x Y" = "Inv", "y X" = "Inv", "Y x" = "Inv",
               "x y" = "Flp", "Y X" = "Flp")
  set.seed(1)
  sims <- loadSimulations(60)
  all4 <- concatenatePatterns(allSignedPermutations(4))
  gb <- combineObjects(c(sims, lapply(sims[1:4], \(g) withStrandedBridges(adjacent(g))),
                         list(all4, jitterGaps(all4))))
  tseq <- as.character(seqnames(gb))
  last <- c(tseq[-1] != tseq[-length(gb)], TRUE)   # Last range of each target sequence
  for (tol in c(Inf, 15)) {
    name <- bruteWindowNames(gb, 2, tol)
    expected <- unname(classOf[name])
    expected[is.na(name)] <- "Scr"
    expected[last] <- "Bnd"
    expect_equal(as.character(flagPairs(gb, tol = tol)$pairs), expected)
  }
  expect_setequal(as.character(flagPairs(gb)$pairs), c("Col", "Inv", "Flp", "Scr", "Bnd"))
})

test_that("the strand of the query ranges is ignored", {
  set.seed(1)
  all4 <- concatenatePatterns(allSignedPermutations(4))
  expect_identical(flagPairs(randomQueryStrands(all4))$pairs, flagPairs(all4)$pairs)
})

test_that("short objects have all the levels", {
  lv <- c("Col", "Inv", "Flp", "Scr", "Bnd")
  expect_identical(flagPairs(exampleInversion[0])$pairs, factor(character(0), levels = lv))
  expect_identical(flagPairs(exampleInversion[1])$pairs, factor("Bnd", levels = lv))
})

test_that("details = TRUE names the windows of two ranges", {
  expect_equal(flagPairs(exampleInversion, details = TRUE)$pairsPattern, c("X y", "x Y", NA))
  expect_null(flagPairs(exampleInversion)$pairsPattern)
})

test_that("unsorted objects are refused", {
  expect_error(flagPairs(rev(exampleInversion)), "non-sorted")
})

test_that("colinearity is the class Col", {
  set.seed(1)
  for (gb in c(loadSimulations(10), list(exampleColinear3, exampleInversion, exampleTranslocation))) {
    mixed <- gb
    strand(mixed)[sample(length(gb), 2)] <- "*"
    for (g in list(gb, mixed, unstrand(gb)))
      expect_identical(colinearWithNext(g), flagPairs(g)$pairs %in% "Col")
  }
})

test_that("the pairs of what remains after iterateSVs() are not colinear", {
  # An inversion at the end of a sequence has one flank only: no pattern
  # describes it, and its junction remains.
  gb <- permutationVectorToGBreaks(c(1, 2, -3, 4, -5))
  sv <- iterateSVs(gb, scales = 0)
  expect_equal(sv$name, "Inv a")
  expect_equal(as.character(flagPairs(metadata(sv)$remaining)$pairs), c("Inv", "Bnd"))
  # What remains is coalesced.
  classes <- character(0)
  for (gb in loadSimulations(30)) {
    remaining <- metadata(iterateSVs(gb, scales = 0))$remaining
    pairs <- flagPairs(remaining)$pairs
    expect_false(any(pairs %in% "Col"))
    classes <- c(classes, as.character(pairs))
  }
  expect_true(all(c("Inv", "Scr", "Bnd") %in% classes))
})
