# The table of patterns, and the inversions that findSVs() finds with each
# kind of pattern (tests of the former flag functions).

p <- structuralVariantPatterns()
# Positions of the left flanks of the windows that match a pattern of the
# given type: the inversions of one window have the same rearranged ranges.
svAt <- function(gb, type, ...) {
  sv <- findSVs(gb, ...)
  unique(start(sv$index)[sv$type == "Inv" & startsWith(sv$name, type)]) - 1L
}

test_that("the table lists 30 patterns with their names and permutations", {
  expect_equal(nrow(p), 30)
  expect_equal(levels(p$type), c("Inv", "Twi", "Dbl", "Tpl"))
  expect_equal(as.vector(table(p$type)), c(1, 1, 2, 26))
  expect_equal(anyDuplicated(p$name), 0)
  expect_equal(p$pattern, vapply(as.list(p$permutation), patternName, ""))
  expect_equal(p$name, paste(p$type, sub("^X (.*) Y$", "\\1", p$pattern)))
  expect_equal(p$rearrangements, c(Inv = 1, Twi = 2, Dbl = 2, Tpl = 3)[as.character(p$type)],
               ignore_attr = TRUE)
  # 8 triple inversions with 4 central ranges, and 18 with 5
  expect_equal(as.vector(table(lengths(p$permutation[p$type == "Tpl"]))), c(8, 18))
  # The window of each pattern gives its simple inversions, named after it
  for (k in seq_len(nrow(p))) {
    sv <- findSVs(permutationVectorToGBreaks(p$permutation[[k]]))
    expect_equal(sv$name, rep(p$name[k], p$rearrangements[k]))
    expect_true(all(sv$type == "Inv"))
  }
})

test_that("the table describes the simple inversions of each pattern", {
  expect_equal(lengths(p$inversions, use.names = FALSE), p$rearrangements)
  inversions <- function(name) p$inversions[[which(p$name == name)]]
  expect_equal(inversions("Inv a"),       "A")
  expect_equal(inversions("Twi a b"),     c("A", "B"))
  expect_equal(inversions("Dbl b c A"),   c("A-B", "B-C"))
  expect_equal(inversions("Dbl C a b"),   c("A-B", "B-C"))
  expect_equal(inversions("Tpl D B e a c"), c("A-C", "B-D", "C-E"))
  # They are the ranges that the inversions span on the target genome.
  for (k in seq_len(nrow(p))) {
    gb <- permutationVectorToGBreaks(p$permutation[[k]])
    sv <- findSVs(gb)
    letter <- function(i) LETTERS[i - 1]
    first <- letter(match(start(sv), start(gb)))
    last  <- letter(match(end(sv), end(gb)))
    expect_equal(ifelse(first == last, first, paste0(first, "-", last)), p$inversions[[k]])
  }
})

test_that("the internal tables match the table of patterns", {
  # tripleInversionPatterns and patternInversions are internal data
  # (R/sysdata.rda), made by data-raw/StructuralVariantPatterns.R, which also
  # checks how they were enumerated.  The tests of findSVs() check their
  # inversions against an independent derivation (bruteCycles()) and when the
  # genomes are swapped.
  expect_equal(names(tripleInversionPatterns), p$pattern[p$type == "Tpl"])
  expect_true(all(vapply(tripleInversionPatterns, is.integer, TRUE)))
  expect_setequal(names(patternInversions), p$pattern)
  for (k in seq_len(nrow(p))) {
    inversions <- patternInversions[[p$pattern[k]]]
    expect_length(inversions, p$rearrangements[k])
    # Junction i is between ranges i and i + 1 of the window.
    junctions <- seq_len(length(p$permutation[[k]]) - 1)
    for (x in inversions) {
      expect_true(all(x$t %in% junctions))
      expect_true(all(x$q %in% junctions))
    }
  }
})

# Inversions

# Range 1 lies on the query between the first two ranges of a triplet that
# would otherwise be an inversion, so the triplet is not adjacent on the query.
rangeOneInside <- list(
  plus  = GBreaks(target = GRanges(c("chrA:1-50:+", "chrA:100-110:+", "chrA:120-130:-", "chrA:140-150:+")),
                  query  = GRanges(c("chrB:112-118", "chrB:100-110",  "chrB:120-130",   "chrB:140-150"))),
  minus = GBreaks(target = GRanges(c("chrA:1-50:+", "chrA:100-110:-", "chrA:120-130:+", "chrA:140-150:-")),
                  query  = GRanges(c("chrB:132-138", "chrB:140-150",  "chrB:120-130",   "chrB:100-110"))))

test_that("a range between the window ranges on the query prevents the match, even if it is range 1", {
  for (gb in rangeOneInside) {
    expect_length(svAt(gb, "Inv"), 0)
    # Same object with an unrelated range in front, on another sequence so
    # that it overlaps nothing, so that the range between the triplet ranges
    # is range 2.
    extra <- GBreaks(target = GRanges("chr0:1-5:+"), query = GRanges("chrC:1-5"))
    seqlevels(extra) <- c("chr0", "chrA")
    seqlevels(extra$query) <- c("chrB", "chrC")
    gb2 <- c(extra, gb)
    expect_true(isSorted(gb2))
    expect_length(svAt(gb2, "Inv"), 0)
  }
})

# Double inversions

dblExamples <- list(exampleDoubleInversion1, exampleDoubleInversion2,
                    exampleDoubleInversion3, exampleDoubleInversion4)

# Put the flanks (ranges 1 and 5) on the opposite strand, as if the query
# genome around the central triplet was read on its other strand.  The central
# triplet is unchanged, but it now requires three inversions.
flipFlanks <- function(gb) {
  strand(gb)[c(1, 5)] <- ifelse(strand(gb)[c(1, 5)] == "+", "-", "+")
  gb$query[c(1, 5)] <- gb$query[c(5, 1)]
  gb
}

test_that("the double inversion examples are found, in both readings", {
  sv <- lapply(dblExamples, findSVs)
  # Two inversions each, named after the pattern
  expect_equal(lengths(sv), rep(2, 4))
  expect_equal(vapply(sv, \(x) unique(x$name), ""), c("Dbl b c A", "Dbl C a b", "Dbl C a b", "Dbl b c A"))
  # Inversions are on the strand opposite to their flanks.
  expect_equal(vapply(sv, \(x) unique(as.character(strand(x))), ""), c("-", "-", "+", "+"))
  for (x in sv) {
    expect_equal(as.character(x$index), c("2-4", "2-4"))
    expect_equal(as.character(granges(x), ignore.strand = TRUE), c("chrA:200-390", "chrA:300-490"))
  }
})

test_that("tol limits the gaps of double inversions on both genomes", {
  # The gaps between the ranges of the examples are 9 bases wide.
  for (gb in dblExamples) {
    expect_equal(svAt(gb, "Dbl", tol = 9), 1L)
    expect_length(svAt(gb, "Dbl", tol = 8), 0)
  }
})

test_that("removing a double inversion leaves the colinear flanks", {
  for (gb in dblExamples) {
    rm <- removeSVs(gb, findSVs(gb))
    expect_length(rm, 1)
    expect_equal(as.character(granges(rm), ignore.strand = TRUE), "chrA:100-590")
    expect_equal(as.character(rm$query), "chrB:100-590")
  }
})

test_that("windows that are not double inversions are not reported as such", {
  for (gb in dblExamples) {
    # Flanks on the opposite strand
    expect_length(svAt(flipFlanks(gb), "Dbl"), 0)
    # Flanks that are not colinear with the triplet
    q <- gb$query
    seqlevels(q) <- c(seqlevels(q), "chrD", "chrE")
    seqnames(q)[c(1, 5)] <- c("chrD", "chrE")
    noFlanks <- gb
    noFlanks$query <- q
    expect_length(svAt(noFlanks, "Dbl"), 0)
    # Ranges on different target sequences
    expect_length(svAt(moveToOtherTargetSeq(gb, 1), "Dbl"), 0)
    expect_length(svAt(moveToOtherTargetSeq(gb, 5), "Dbl"), 0)
    # The central triplet alone
    expect_length(svAt(gb[2:4], "Dbl"), 0)
  }
  for (gb in list(exampleColinear5, exampleInversion5uncollapsed,
                  exampleNestedInversions, exampleClownInversion))
    expect_length(svAt(gb, "Dbl"), 0)
})

# Twin inversions

test_that("twin inversions are found in both readings, within tol", {
  twinRev <- exampleTwinInversions |> reverse() |> sort(ignore.strand = TRUE)
  for (gb in list(exampleTwinInversions, twinRev)) {
    sv <- findSVs(gb)
    expect_equal(sv$name, c("Twi a b", "Twi a b"))
    expect_equal(as.character(sv$index), c("2-3", "2-3"))
    expect_equal(width(sv), width(gb)[2:3])
    # The gaps between the ranges of the example are 9 bases wide.
    expect_equal(svAt(gb, "Twi", tol = 9), 1L)
    expect_length(svAt(gb, "Twi", tol = 8), 0)
    expect_length(svAt(moveToOtherTargetSeq(gb, 1), "Twi"), 0)
    expect_length(svAt(moveToOtherTargetSeq(gb, 4), "Twi"), 0)
  }
  expect_equal(as.character(strand(findSVs(twinRev))), c("+", "+"))
  expect_length(svAt(exampleNotTwinInversions, "Twi"), 0)
})

# Triple inversions

tpl <- p$permutation[p$type == "Tpl"]
starts <- cumsum(c(1, head(lengths(tpl), -1)))

test_that("triple inversions are found inside longer objects", {
  # Two colinear ranges on each side of each pattern: each window starts
  # at the third range of its pattern.
  long <- concatenatePatterns(lapply(as.list(tpl), \(v) {
    w <- length(v)
    c(1, 2, v + 2 * sign(v), w + 3, w + 4)
  }))
  third <- cumsum(c(1, head(lengths(tpl) + 4, -1))) + 2
  expect_equal(svAt(long, "Tpl"), third)
  # Coalescing merges each right flank with the next left flank: neighbouring
  # windows share one range.
  expect_equal(svAt(coalesce_contigs(long), "Tpl"), starts - seq_along(starts) + 1)
  # With zero-width bridges between the colinear ranges
  bridged <- withBridges(adjacent(long))
  expect_equal(svAt(bridged, "Tpl"),
               which(start(bridged) %in% start(long)[third] & width(bridged) > 0))
})

test_that("other windows of 4 central ranges are not triple inversions", {
  core <- as.matrix(expand.grid(rep(list(2:5), 4)))
  core <- core[apply(core, 1, \(r) length(unique(r)) == 4), ]
  signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), 4)))
  windows <- list()
  for (i in seq_len(nrow(core))) for (j in seq_len(nrow(signs))) {
    q <- c(1, core[i, ] * signs[j, ], 6)     # window in query order
    v <- integer(6)
    v[abs(q)] <- sign(q) * seq_along(q)      # permutation vector
    windows <- c(windows, list(v))
  }
  expect_length(windows, 384)
  keys <- vapply(as.list(tpl), \(v) paste(v, collapse = ","), "")
  isTriple <- vapply(windows, \(v) paste(v, collapse = ",") %in% keys, logical(1))
  expect_equal(sum(isTriple), 8)
  # All 384 windows one after the other: only the triple inversions are of
  # type Tpl.
  expect_equal(svAt(concatenatePatterns(windows), "Tpl"), 6 * (which(isTriple) - 1) + 1)
})

test_that("a simulation made of three overlapping inversions is found", {
  # sim004 was made by inverting 6..12, then 4 5 -12 ... -7, then
  # 11 12 -5 -4 -6 13: each inversion overlaps the next one.
  sv <- findSVs(coalesce_contigs(loadSimulations(4)[[4]]))
  sv <- sv[startsWith(sv$name, "Tpl")]
  expect_equal(start(sv$index) - 1L, c(1L, 1L, 1L))
  expect_equal(sv$name, rep("Tpl C e B A d", 3))
  expect_equal(as.character(strand(sv)), c("-", "-", "-"))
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
  expect_length(svAt(examples, "Tpl"), 0)
})

test_that("tol, target sequences and strands are respected", {
  v <- tpl[[which(p$name[p$type == "Tpl"] == "Tpl b c d a")]]
  # Gaps of 10 bases between consecutive blocks on both genomes
  expect_equal(svAt(permutationVectorToGBreaks(v), "Tpl", tol = 10), 1L)
  expect_length(svAt(permutationVectorToGBreaks(v), "Tpl", tol = 9), 0)
  expect_length(svAt(permutationVectorToGBreaks(v, tsplit = c(3, 3)), "Tpl"), 0)
  expect_length(svAt(unstrand(permutationVectorToGBreaks(v)), "Tpl"), 0)
})
