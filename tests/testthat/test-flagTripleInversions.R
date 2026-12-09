tpl <- tripleInversionArrangements
flagged <- function(gb, ...) which(as.vector(flagTripleInversions(gb, ...)$Tpl))

test_that("the table has 8 arrangements of 4 central ranges and 18 of 5", {
  expect_equal(as.vector(table(lengths(tpl))), c(8, 18))
  expect_equal(names(tpl), vapply(tpl, arrangementName, "", USE.NAMES = FALSE))
})

test_that("each arrangement is flagged on its left flank, in both readings", {
  for (i in seq_along(tpl)) {
    gb <- permutationVectorToGBreaks(tpl[[i]])
    f <- flagTripleInversions(gb, details = TRUE)
    expect_equal(which(as.vector(f$Tpl)), 1L)
    expect_equal(f$TplArrangement[1], names(tpl)[i])
    other <- reverse(gb, query = TRUE) |> sort(ignore.strand = TRUE)
    f <- flagTripleInversions(other, details = TRUE)
    expect_equal(which(as.vector(f$Tpl)), 1L)
    expect_equal(f$TplArrangement[1], arrangementName(otherStrandArrangement(tpl[[i]])))
  }
})

test_that("the arrangements are found after swapping the genomes", {
  for (v in tpl)
    expect_equal(flagged(swap(permutationVectorToGBreaks(v), sort = TRUE)), 1L)
})

test_that("the arrangements are found inside longer objects", {
  for (v in tpl) {
    w <- length(v)
    # Two colinear ranges on each side: the window starts at range 3.
    long <- permutationVectorToGBreaks(c(1, 2, v + 2 * sign(v), w + 3, w + 4))
    expect_equal(flagged(long), 3L)
    expect_equal(flagged(coalesce_contigs(long)), 1L)
    # With zero-width bridges between the colinear ranges
    bridged <- withBridges(adjacent(long))
    expect_equal(flagged(bridged), which(start(bridged) == 300 & width(bridged) > 0))
  }
})

test_that("the arrangements carry no other flag", {
  for (v in tpl) {
    gb <- permutationVectorToGBreaks(v)
    tr <- flagTranslocations(gb)
    flags <- list(flagInversions(gb)$inv, flagDoubleInversions(gb)$Dbl,
                  flagTwinInversions(gb)$twi, tr$tra, tr$trs)
    expect_false(any(vapply(flags, \(x) any(as.vector(x)), logical(1))))
  }
})

test_that("other windows of 4 central ranges are not flagged", {
  core <- as.matrix(expand.grid(rep(list(2:5), 4)))
  core <- core[apply(core, 1, \(r) length(unique(r)) == 4), ]
  signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), 4)))
  keys <- vapply(tpl, \(v) paste(v, collapse = ","), "")
  nflagged <- 0
  for (i in seq_len(nrow(core))) for (j in seq_len(nrow(signs))) {
    p <- c(1, core[i, ] * signs[j, ], 6)     # window in query order
    v <- integer(6)
    v[abs(p)] <- sign(p) * seq_along(p)      # permutation vector
    isTriple <- paste(v, collapse = ",") %in% keys
    expect_equal(length(flagged(permutationVectorToGBreaks(v))) == 1, isTriple)
    nflagged <- nflagged + isTriple
  }
  expect_equal(nflagged, 8)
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
  for (gb in list(exampleInversion, exampleNestedInversions, exampleDoubleInversion1,
                  exampleDoubleInversion2, exampleDoubleInversion3, exampleDoubleInversion4,
                  exampleClownInversion, exampleTwinInversions, exampleTranslocation,
                  exampleInversionGarg2019, exampleInversionBader2001,
                  exampleInversionHP1999fig4a, exampleInversionHP1999fig4b,
                  exampleInversionBergeron2005a, exampleInversionBergeron2005b))
    expect_length(flagged(gb), 0)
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
