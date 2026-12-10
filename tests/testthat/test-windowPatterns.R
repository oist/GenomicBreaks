# The window pattern matcher, and the structural variants of findSVs() that
# it finds, checked against bruteWindowNames(), a direct implementation of the
# definition.

# The patterns of findSVs(), written out independently of the tables of the
# package (except for the triple inversions).
invPatterns <- list(c(1, -2, 3))              # X a Y
twiPatterns <- list(c(1, -2, -3, 4))          # X a b Y
dblPatterns <- list(c(1, 4, -2, -3, 5),       # X b c A Y
                    c(1, -3, -4, 2, 5))       # X C a b Y

test_that("patterns are named and read on the other strand", {
  expect_equal(patternName(c(1, 4, -2, -3, 5)), "X b c A Y")
  expect_equal(otherStrandReading(c(1, 4, -2, -3, 5)), c(-5, -2, 4, 3, -1))
  expect_equal(patternName(otherStrandReading(c(1, 4, -2, -3, 5))), "y a C B x")
})

test_that("the look-ahead values are a DataFrame of windows", {
  # X b c A Y: the query reads X B C A Y, and B and C are on the minus strand.
  la <- windowLookAhead(exampleDoubleInversion1, 5)
  expect_s4_class(la, "DataFrame")
  expect_equal(nrow(la), 5)
  expect_s4_class(la$qnext,  "IntegerList")
  expect_s4_class(la$qgap,   "IntegerList")
  expect_s4_class(la$tgap,   "IntegerList")
  expect_s4_class(la$strand, "FactorList")
  expect_s4_class(la$tseq,   "FactorList")
  expect_equal(la$qnext[[1]], c(2L, 3L, 1L, -2L, NA))
  expect_equal(la$qnext[[2]], c(3L, 1L, -2L, NA, NA))  # Padded past the end
  expect_equal(as.character(la$strand[[1]]), c("+", "+", "-", "-", "+"))
  expect_equal(la$qgap[[1]], c(9L, 9L, 9L, 9L, NA))
  expect_equal(la$qrank[[1]], c(1L, 4L, 2L, 3L, 5L))    # X B C A Y on the query
  expect_equal(la$tgap[[1]], c(9L, 9L, 9L, 9L, NA))     # NA: last of the sequence
  expect_equal(as.character(la$tseq[[2]]), c(rep("chrA", 4), NA))
})

test_that("windows of several widths are named in one pass", {
  # An inversion (X a Y, on range 1) followed by a double inversion (X b c A Y,
  # on range 3); windows that are not one block on the query have no name.
  gb <- permutationVectorToGBreaks(c(1, -2, 3, 6, -4, -5, 7))
  names <- windowPatterns(gb, 3:5)
  expect_s4_class(names, "DataFrame")
  expect_equal(colnames(names), c("w3", "w4", "w5"))
  expect_equal(names$w3, c("X a Y", NA, NA, "a y X", NA, NA, NA))
  expect_equal(names$w4, c(NA, NA, "X b y A", "a b X Y", NA, NA, NA))
  expect_equal(names$w5, c(NA, "x A c y B", "X b c A Y", NA, NA, NA, NA))
  # The names are those of the permutation vectors of the windows
  expect_equal(names$w5[2], patternName(c(-1, 2, 5, -3, -4)))
  # Ranges on the * strand, and gaps wider than tol, break windows
  expect_true(all(is.na(windowPatterns(unstrand(gb), 3:5)$w3)))
  expect_true(all(is.na(windowPatterns(gb, 3, tol = 9)$w3)))
  expect_equal(windowPatterns(gb, 3, tol = 10)$w3, names$w3)
})

test_that("range 1 is seen when testing query adjacency", {
  # Range 1 lies on the query between ranges 2 and 3.
  gb <- GBreaks(target = GRanges(c("chrA:1-50:+", "chrA:100-110:+", "chrA:120-130:-", "chrA:140-150:+")),
                query  = GRanges(c("chrB:112-118", "chrB:100-110",  "chrB:120-130",   "chrB:140-150")))
  expect_equal(windowPatterns(gb, 2)$w2, c("Y X", NA, "x Y", NA))
  # Ranges 4 and 5 of the Garg et al. (2019) example are separated by range 1
  # on the query.
  expect_true(is.na(windowPatterns(exampleInversionGarg2019, 2)$w2[4]))
})

# Objects on which the matcher and findSVs() are compared with the
# brute-force implementation, combined in one object.
set.seed(1)
sims <- loadSimulations(60)
all4 <- concatenatePatterns(allSignedPermutations(4))
all5 <- concatenatePatterns(allSignedPermutations(5))
tpl  <- concatenatePatterns(c(unname(tripleInversionPatterns),
                                  lapply(tripleInversionPatterns, otherStrandReading),
                                  lapply(1:100, \(i) sample(6) * sample(c(-1, 1), 6, TRUE)),
                                  lapply(1:100, \(i) sample(7) * sample(c(-1, 1), 7, TRUE))))
combined <- combineObjects(c(
  list(exampleInversion, exampleColinear5, exampleInversion5uncollapsed,
       exampleNestedInversions, exampleClownInversion, exampleTwinInversions,
       exampleNotTwinInversions, exampleTranslocation, exampleDoubleInversion1,
       exampleDoubleInversion2, exampleDoubleInversion3, exampleDoubleInversion4,
       exampleInversionBader2001, exampleInversionBergeron2005b),
  sims, lapply(sims[1:20], unstrand),
  lapply(sims[1:10], \(gb) withBridges(adjacent(gb))),
  lapply(sims[1:10], \(gb) withStrandedBridges(adjacent(gb))),
  list(all4, jitterGaps(all4), randomQueryStrands(all4), all5, tpl, jitterGaps(tpl),
       randomQueryStrands(tpl))))

# Names of all windows of 3 to 7 ranges, with tol = Inf and tol = 15
widths <- 3:7
bruteNames <- lapply(c(all = Inf, tol15 = 15), \(tol)
  setNames(lapply(widths, \(w) bruteWindowNames(combined, w, tol)), paste0("w", widths)))

test_that("the names of all windows follow the definition", {
  for (tol in names(bruteNames)) {
    names <- windowPatterns(combined, widths, tol = c(all = Inf, tol15 = 15)[[tol]])
    for (w in names(names)) expect_equal(names[[w]], bruteNames[[tol]][[w]])
  }
  # Each width has hundreds of named windows, some of which tol removes
  named <- sapply(bruteNames, \(x) sapply(x, \(y) sum(!is.na(y))))
  expect_true(all(named > 500))
  expect_true(all(named[, "tol15"] < named[, "all"]))
})

test_that("the names of the windows of two ranges follow the definition", {
  # Windows of two ranges, used for colinearity (see test-colinearity.R)
  for (tol in c(Inf, 15))
    expect_equal(windowPatterns(combined, 2, tol)$w2, bruteWindowNames(combined, 2, tol))
})

# The structural variant expected for each window whose name is one of the
# patterns, in either reading: its first rearranged range and its width,
# then its name (the type and the central letters of the pattern read with
# the flanks on the plus strand).
tables <- list(Inv = invPatterns, Twi = twiPatterns, Dbl = dblPatterns,
               Tpl = unname(tripleInversionPatterns))
readingNames <- unlist(lapply(names(tables), \(type) lapply(tables[[type]], \(v) {
  name <- paste(type, sub("^X (.*) Y$", "\\1", patternName(v)))
  setNames(c(name, name), c(patternName(v), patternName(otherStrandReading(v))))
})))
expectedSVs <- lapply(bruteNames, \(names) sort(unlist(lapply(seq_along(widths), \(k) {
  i <- which(names[[k]] %in% names(readingNames))
  paste(i + 1, widths[k], readingNames[names[[k]][i]])
}))))
# The inversions of one window have the same rearranged ranges and name.
foundSVs <- function(gb, tol) {
  sv <- findSVs(gb, tol = tol)
  sv <- sv[sv$type != "Tra"]
  sort(unique(paste(start(sv$index), width(sv$index) + 2, sv$name)))
}

test_that("findSVs() reports the windows whose names are patterns", {
  expect_equal(foundSVs(combined, Inf), expectedSVs$all)
  expect_equal(foundSVs(combined, 15),  expectedSVs$tol15)
})

test_that("the comparisons are not made of a few windows", {
  count <- function(type, tol = "all") sum(grepl(paste0(" ", type, " "), expectedSVs[[tol]]))
  # The signed permutations of 4 (counted as they are, with jittered gaps and
  # with stranded query ranges) and of 5 contain 20 and 160 inversions, 5 and
  # 22 twin inversions, and 2 and 8 double inversions; the double inversion
  # examples add 4.
  expect_gte(count("Inv"), 3 * 20 + 160)
  expect_gte(count("Twi"), 3 * 5 + 22)
  expect_gte(count("Dbl"), 3 * 2 + 8 + 4)
  # Each pattern in both readings, as they are, with jittered gaps and
  # with stranded query ranges
  expect_gte(count("Tpl"), 3 * 2 * 26)
  for (type in c("Inv", "Twi", "Dbl", "Tpl")) {
    expect_gt(count(type, "tol15"), 0)
    expect_lt(count(type, "tol15"), count(type))
  }
})

test_that("tol limits the gaps on both genomes", {
  # Gaps of 10 bases between consecutive blocks on both genomes
  gb <- permutationVectorToGBreaks(c(1, 4, -2, -3, 5))
  expect_equal(findSVs(gb, tol = 10)$name, c("Dbl b c A", "Dbl b c A"))
  expect_length(findSVs(gb, tol = 9), 0)
})

test_that("short objects return windows of the right length", {
  for (n in 1:4)
    expect_equal(nrow(windowPatterns(exampleDoubleInversion1[seq_len(n)], 3:5)), n)
})
