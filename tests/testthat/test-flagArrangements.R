# The generic arrangement matcher and the flag functions built on it, checked
# against bruteWindowNames() and bruteArrangements(), a direct implementation
# of the definition.

# The arrangements of the flag functions, written out independently of the
# tables of the package.
invArrangements <- list(c(1, -2, 3))              # X a Y
twiArrangements <- list(c(1, -2, -3, 4))          # X a b Y
dblArrangements <- list(c(1, 4, -2, -3, 5),       # X b c A Y
                        c(1, -3, -4, 2, 5))       # X C a b Y

test_that("arrangements are named and read on the other strand", {
  expect_equal(arrangementName(c(1, 4, -2, -3, 5)), "X b c A Y")
  expect_equal(otherStrandArrangement(c(1, 4, -2, -3, 5)), c(-5, -2, 4, 3, -1))
  expect_equal(arrangementName(otherStrandArrangement(c(1, 4, -2, -3, 5))), "y a C B x")
})

test_that("the look-ahead values are a DataFrame of windows", {
  # X b c A Y: the query reads X B C A Y, and B and C are on the minus strand.
  la <- arrangementLookAhead(exampleDoubleInversion1, 5)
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
  names <- windowArrangements(gb, 3:5)
  expect_s4_class(names, "DataFrame")
  expect_equal(colnames(names), c("w3", "w4", "w5"))
  expect_equal(names$w3, c("X a Y", NA, NA, "a y X", NA, NA, NA))
  expect_equal(names$w4, c(NA, NA, "X b y A", "a b X Y", NA, NA, NA))
  expect_equal(names$w5, c(NA, "x A c y B", "X b c A Y", NA, NA, NA, NA))
  # The names are those of the permutation vectors of the windows
  expect_equal(names$w5[2], arrangementName(c(-1, 2, 5, -3, -4)))
  # Ranges on the * strand, and gaps wider than tol, break windows
  expect_true(all(is.na(windowArrangements(unstrand(gb), 3:5)$w3)))
  expect_true(all(is.na(windowArrangements(gb, 3, tol = 9)$w3)))
  expect_equal(windowArrangements(gb, 3, tol = 10)$w3, names$w3)
})

test_that("the matcher finds the bundled double inversions", {
  for (gb in list(exampleDoubleInversion1, exampleDoubleInversion2,
                  exampleDoubleInversion3, exampleDoubleInversion4))
    expect_equal(which(!is.na(flagArrangements(gb, dblArrangements))), 1)
  expect_equal(flagArrangements(exampleDoubleInversion1, dblArrangements)[1], "X b c A Y")
  expect_equal(flagArrangements(exampleDoubleInversion4, dblArrangements)[1], "y a C B x")
})

# Objects on which the matcher and the flag functions are compared with the
# brute-force implementation, combined in one object.
set.seed(1)
sims <- loadSimulations(60)
all4 <- concatenateArrangements(allSignedArrangements(4))
all5 <- concatenateArrangements(allSignedArrangements(5))
tpl  <- concatenateArrangements(c(unname(tripleInversionArrangements),
                                  lapply(tripleInversionArrangements, otherStrandArrangement),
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
    names <- windowArrangements(combined, widths, tol = c(all = Inf, tol15 = 15)[[tol]])
    for (w in names(names)) expect_equal(names[[w]], bruteNames[[tol]][[w]])
  }
  # Each width has hundreds of named windows, some of which tol removes
  named <- sapply(bruteNames, \(x) sapply(x, \(y) sum(!is.na(y))))
  expect_true(all(named > 500))
  expect_true(all(named[, "tol15"] < named[, "all"]))
})

tables <- list(inv = invArrangements, twi = twiArrangements, Dbl = dblArrangements,
               Tpl = tripleInversionArrangements)
# Expected names of the matched arrangements, with tol = Inf and tol = 15
expected <- lapply(tables, \(arr) list(all   = bruteArrangements(bruteNames$all,   arr),
                                       tol15 = bruteArrangements(bruteNames$tol15, arr)))

test_that("the matcher follows the definition of the arrangements", {
  for (t in names(tables)) {
    expect_equal(flagArrangements(combined, tables[[t]]),           expected[[t]]$all)
    expect_equal(flagArrangements(combined, tables[[t]], tol = 15), expected[[t]]$tol15)
  }
})

test_that("the flag functions follow the definition of the arrangements", {
  e <- lapply(expected, \(x) lapply(x, \(y) !is.na(y)))
  expect_equal(as.vector(flagInversions(combined)$inv),                 e$inv$all)
  expect_equal(as.vector(flagInversions(combined, tol = 15)$inv),       e$inv$tol15)
  expect_equal(as.vector(flagTwinInversions(combined)$twi),             e$twi$all)
  expect_equal(as.vector(flagTwinInversions(combined, tol = 15)$twi),   e$twi$tol15)
  expect_equal(as.vector(flagDoubleInversions(combined)$Dbl),           e$Dbl$all)
  expect_equal(as.vector(flagDoubleInversions(combined, tol = 15)$Dbl), e$Dbl$tol15)
  expect_equal(as.vector(flagTripleInversions(combined)$Tpl),           e$Tpl$all)
  expect_equal(as.vector(flagTripleInversions(combined, tol = 15)$Tpl), e$Tpl$tol15)
})

test_that("the comparisons are not made only of FALSE values", {
  count <- function(t, tol = "all") sum(!is.na(expected[[t]][[tol]]))
  # The signed arrangements of 4 (counted as they are, with jittered gaps and
  # with stranded query ranges) and of 5 contain 20 and 160 inversions, 5 and
  # 22 twin inversions, and 2 and 8 double inversions; the double inversion
  # examples add 4.
  expect_gte(count("inv"), 3 * 20 + 160)
  expect_gte(count("twi"), 3 * 5 + 22)
  expect_gte(count("Dbl"), 3 * 2 + 8 + 4)
  # Each arrangement in both readings, as they are, with jittered gaps and
  # with stranded query ranges
  expect_gte(count("Tpl"), 3 * 2 * 26)
  expect_gt(count("inv", "tol15"), 0)
  expect_lt(count("inv", "tol15"), count("inv"))
  expect_gt(count("twi", "tol15"), 0)
  expect_lt(count("twi", "tol15"), count("twi"))
  expect_gt(count("Dbl", "tol15"), 0)
  expect_lt(count("Dbl", "tol15"), count("Dbl"))
  expect_gt(count("Tpl", "tol15"), 0)
  expect_lt(count("Tpl", "tol15"), count("Tpl"))
})

test_that("tol limits the gaps on both genomes", {
  # Gaps of 10 bases between consecutive blocks on both genomes
  gb <- permutationVectorToGBreaks(c(1, 4, -2, -3, 5))
  expect_true (!is.na(flagArrangements(gb, dblArrangements, tol = 10)[1]))
  expect_false(!is.na(flagArrangements(gb, dblArrangements, tol =  9)[1]))
})

test_that("short objects return a vector of the right length", {
  for (n in 0:4)
    expect_length(flagArrangements(exampleDoubleInversion1[seq_len(n)], dblArrangements), n)
})
