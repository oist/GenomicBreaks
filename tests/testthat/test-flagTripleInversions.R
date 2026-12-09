tpl <- tripleInversionArrangements
flagged <- function(gb, ...) which(as.vector(flagTripleInversions(gb, ...)$Tpl))

test_that("the table has 8 arrangements of 4 central ranges and 18 of 5", {
  expect_equal(as.vector(table(lengths(tpl))), c(8, 18))
  expect_equal(names(tpl), vapply(tpl, arrangementName, "", USE.NAMES = FALSE))
})

# All the arrangements one after the other on both genomes (see
# concatenateArrangements()), and the position of the left flank of each.
# Where two arrangements meet, the right flank of one and the left flank of
# the next are colinear neighbours, which no table of arrangements contains:
# windows across these junctions are never flagged.
all26  <- concatenateArrangements(unname(tpl))
starts <- cumsum(c(1, head(unname(lengths(tpl)), -1)))

test_that("each arrangement is flagged on its left flank, in both readings", {
  f <- flagTripleInversions(all26, details = TRUE)
  expect_equal(which(as.vector(f$Tpl)), starts)
  expect_equal(f$TplArrangement[starts], names(tpl))
  other <- reverse(all26, query = TRUE) |> sort(ignore.strand = TRUE)
  f <- flagTripleInversions(other, details = TRUE)
  expect_equal(which(as.vector(f$Tpl)), starts)
  expect_equal(f$TplArrangement[starts],
               vapply(tpl, \(v) arrangementName(otherStrandArrangement(v)), "", USE.NAMES = FALSE))
})

test_that("the arrangements are found after swapping the genomes", {
  expect_equal(flagged(swap(all26, sort = TRUE)), starts)
})

test_that("the arrangements are found inside longer objects", {
  # Two colinear ranges on each side of each arrangement: each window starts
  # at the third range of its arrangement.
  long <- concatenateArrangements(lapply(tpl, \(v) {
    w <- length(v)
    c(1, 2, v + 2 * sign(v), w + 3, w + 4)
  }))
  third <- cumsum(c(1, head(unname(lengths(tpl)) + 4, -1))) + 2
  expect_equal(flagged(long), third)
  # Coalescing merges each right flank with the next left flank: neighbouring
  # windows share one range.
  expect_equal(flagged(coalesce_contigs(long)), starts - seq_along(starts) + 1)
  # With zero-width bridges between the colinear ranges
  bridged <- withBridges(adjacent(long))
  expect_equal(flagged(bridged),
               which(start(bridged) %in% start(long)[third] & width(bridged) > 0))
})

test_that("the arrangements carry no other flag", {
  tr <- flagTranslocations(all26)
  flags <- list(inv = flagInversions(all26)$inv, Dbl = flagDoubleInversions(all26)$Dbl,
                twi = flagTwinInversions(all26)$twi, tra = tr$tra, trs = tr$trs)
  for (x in flags) expect_false(any(as.vector(x)))
})

test_that("other windows of 4 central ranges are not flagged", {
  core <- as.matrix(expand.grid(rep(list(2:5), 4)))
  core <- core[apply(core, 1, \(r) length(unique(r)) == 4), ]
  signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), 4)))
  windows <- list()
  for (i in seq_len(nrow(core))) for (j in seq_len(nrow(signs))) {
    p <- c(1, core[i, ] * signs[j, ], 6)     # window in query order
    v <- integer(6)
    v[abs(p)] <- sign(p) * seq_along(p)      # permutation vector
    windows <- c(windows, list(v))
  }
  expect_length(windows, 384)
  keys <- vapply(tpl, \(v) paste(v, collapse = ","), "")
  isTriple <- vapply(windows, \(v) paste(v, collapse = ",") %in% keys, logical(1))
  expect_equal(sum(isTriple), 8)
  # All 384 windows one after the other: only the left flanks of the triple
  # inversions are flagged.
  expect_equal(flagged(concatenateArrangements(windows)), 6 * (which(isTriple) - 1) + 1)
})

test_that("a simulation made of three overlapping inversions is flagged", {
  # sim004 was made by inverting 6..12, then 4 5 -12 ... -7, then
  # 11 12 -5 -4 -6 13: each inversion overlaps the next one.
  gb <- coalesce_contigs(loadSimulations(4)[[4]])
  f <- flagTripleInversions(gb, details = TRUE)
  expect_equal(which(as.vector(f$Tpl)), 1L)
  expect_equal(f$TplArrangement[1], "X C e B A d Y")
})

test_that("the bundled examples have no triple inversions", {
  # Each example on sequences of its own (see combineObjects())
  examples <- combineObjects(list(
    exampleInversion, exampleNestedInversions, exampleDoubleInversion1,
    exampleDoubleInversion2, exampleDoubleInversion3, exampleDoubleInversion4,
    exampleClownInversion, exampleTwinInversions, exampleTranslocation,
    exampleInversionGarg2019, exampleInversionBader2001,
    exampleInversionHP1999fig4a, exampleInversionHP1999fig4b,
    exampleInversionBergeron2005a, exampleInversionBergeron2005b))
  expect_length(flagged(examples), 0)
})

test_that("tol, target sequences and strands are respected", {
  v <- tpl[["X b c d a Y"]]
  # Gaps of 10 bases between consecutive blocks on both genomes
  expect_equal(flagged(permutationVectorToGBreaks(v), tol = 10), 1L)
  expect_length(flagged(permutationVectorToGBreaks(v), tol = 9), 0)
  expect_length(flagged(permutationVectorToGBreaks(v, tsplit = c(3, 3))), 0)
  expect_length(flagged(unstrand(permutationVectorToGBreaks(v))), 0)
})

test_that("short objects return a flag of the right length", {
  for (n in 0:5)
    expect_length(flagTripleInversions(exampleDoubleInversion1[seq_len(n)])$Tpl, n)
})
