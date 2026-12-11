# findSVs(), removeSVs() and iterateSVs(), checked against bruteWindowSV()
# and bruteGap(), direct implementations of the definitions.

# The patterns of the tables, written out as in test-windowPatterns.R,
# and the names of their structural variants: the type and the central letters.
svTables <- list(Inv = list(c(1, -2, 3)),
                 Twi = list(c(1, -2, -3, 4)),
                 Dbl = list(c(1, 4, -2, -3, 5), c(1, -3, -4, 2, 5)),
                 Tpl = unname(tripleInversionPatterns))
patterns  <- unlist(unname(svTables), recursive = FALSE)
types         <- rep(names(svTables), lengths(svTables))
expectedNames <- paste(types, sub("^X (.*) Y$", "\\1",
                                  vapply(patterns, patternName, "")))

# All the patterns one after the other on both genomes, and the position
# of the left flank of each.  Where two patterns meet, the right flank of
# one and the left flank of the next are colinear neighbours.
all30  <- concatenatePatterns(patterns)
starts <- cumsum(c(1, head(lengths(patterns), -1)))
otherReading <- function(gb) reverse(gb, query = TRUE) |> sort(ignore.strand = TRUE)

# The stored simulations in one object, coalesced (they share no sequence)
sims <- coalesce_contigs(combineObjects(loadSimulations()))

test_that("the tables hold no colinear neighbours: every junction is a breakpoint", {
  for (v in patterns)
    expect_false(any(diff(v) == 1 & head(sign(v), -1) == tail(sign(v), -1)))
})

# The number of simple inversions of each pattern
nInversions <- unname(c(Inv = 1, Twi = 2, Dbl = 2, Tpl = 3)[types])

test_that("a name and a strand designate one reading of one pattern", {
  arr <- patternReadings()
  # One row per inversion of each reading
  expect_equal(nrow(arr), 2 * sum(nInversions))
  expect_length(unique(arr$window), 60)
  expect_equal(length(unique(arr$name)), 30)
  expect_equal(nrow(unique(as.data.frame(arr[, c("name", "strand")]))), 60)
  expect_equal(nrow(unique(as.data.frame(arr[, c("name", "strand", "window")]))), 60)
  expect_setequal(arr$name, expectedNames)
})

test_that("each pattern of the tables gives its simple inversions, in both readings", {
  for (reading in list(list(gb = all30, strand = "+"),
                       list(gb = otherReading(all30), strand = "-"))) {
    sv <- findSVs(reading$gb)
    # The inversions of one pattern have the same rearranged ranges: those of
    # the pattern.
    expect_equal(start(sv$index), rep(starts + 1, nInversions))
    expect_equal(end(sv$index), rep(starts + lengths(patterns) - 2, nInversions))
    expect_true(all(sv$type == "Inv"))
    expect_equal(sv$name, rep(expectedNames, nInversions))
    # Inversions are on the strand opposite to their flanks.
    expect_equal(as.character(strand(sv)),
                 rep(c("+" = "-", "-" = "+")[[reading$strand]], sum(nInversions)))
  }
})

test_that("the inversions of the patterns are those of the breakpoint graph", {
  # For each pattern alone, in both readings: the junctions of the window
  # where findSVs() puts the breakpoints of each inversion, numbered along
  # each genome, against the cycles of the breakpoint graph.
  for (k in seq_along(patterns)) for (v in list(patterns[[k]], otherStrandReading(patterns[[k]]))) {
    gb <- permutationVectorToGBreaks(v)
    w  <- length(v)
    sv <- findSVs(gb)
    tJunctions <- bruteJunctions(gb, seq_len(w))
    qJunctions <- bruteJunctions(gb$query, order(start(gb$query)))
    found <- lapply(seq_along(sv), \(i) list(t = match(as.character(sv$tbreaks[[i]]), tJunctions),
                                             q = match(as.character(sv$qbreaks[[i]]), qJunctions)))
    expect_false(anyNA(unlist(found)))
    describe <- function(x) sort(vapply(x, \(i) paste(paste(i$t, collapse = ","), paste(i$q, collapse = ",")), ""))
    cycles <- bruteCycles(v)
    sizes  <- sort(lengths(lapply(cycles, `[[`, "t")))
    if (all(sizes == 2)) {
      # No breakpoint is reused: each cycle is one inversion.
      expect_equal(describe(found), describe(cycles))
      # Applied in some order to the target arrangement, the inversions give
      # the query arrangement, read in the direction of the flanks.
      queryOrder <- as.integer(sign(v[order(abs(v))]) * order(abs(v)))
      if (queryOrder[1] < 0) queryOrder <- -rev(queryOrder)
      reached <- lapply(allOrders(seq_along(found)), \(o) replayInversions(w, lapply(found[o], `[[`, "t")))
      expect_true(any(vapply(reached, identical, TRUE, queryOrder)))
    } else if (identical(sizes, 3L)) {
      # Twin inversions: one cycle of three junctions, the middle one shared.
      # The junctions are numbered along each genome: with flanks on the
      # minus strand, the first inversion of the target genome is the last
      # one of the query genome.
      expect_equal(describe(found), if (v[1] > 0) c("1,2 1,2", "2,3 2,3") else c("1,2 2,3", "2,3 1,2"))
    } else {
      # Triple inversions of 4 central ranges: one inversion is the cycle of
      # two junctions; the two others share the cycle of three, one with two
      # junctions on the target genome and three on the query genome, the
      # other with three and two.
      expect_equal(sizes, 2:3)
      small <- cycles[[which(lengths(lapply(cycles, `[[`, "t")) == 2)]]
      large <- cycles[[which(lengths(lapply(cycles, `[[`, "t")) == 3)]]
      isSmall <- describe(found) %in% describe(list(small))
      expect_equal(sum(isSmall), 1)
      others <- found[!vapply(found, \(i) identical(i$t, small$t) && identical(i$q, small$q), TRUE)]
      expect_length(others, 2)
      expect_equal(sort(lengths(lapply(others, `[[`, "t"))), 2:3)
      for (i in others) {
        expect_equal(length(i$t) + length(i$q), 5)
        expect_true(all(i$t %in% large$t) && all(i$q %in% large$q))
      }
      expect_setequal(unlist(lapply(others, `[[`, "t")), large$t)
      expect_setequal(unlist(lapply(others, `[[`, "q")), large$q)
    }
  }
})

test_that("the ranges and the breakpoint regions of the inversions follow their definition", {
  set.seed(1)
  paste1 <- function(grl) vapply(as.list(grl), \(g) paste(as.character(g), collapse = " "), "")
  # The bases between the first and the last region of each element
  between <- function(grl) {
    first <- vapply(as.list(grl), \(g) end(g)[1] + 1L, 1L)
    last  <- vapply(as.list(grl), \(g) start(g)[length(g)] - 1L, 1L)
    paste0(vapply(as.list(grl), \(g) as.character(seqnames(g))[1], ""), ":", first, "-", last)
  }
  for (gb in list(all30, jitterGaps(all30), adjacent(all30), otherReading(jitterGaps(all30)))) {
    sv <- findSVs(gb)
    # On each genome, an inversion spans the bases between its first and its
    # last breakpoint region.
    expect_equal(as.character(granges(sv), ignore.strand = TRUE), between(sv$tbreaks))
    expect_equal(as.character(sv$query), between(sv$qbreaks))
    # Together, the breakpoint regions of the inversions of a pattern are
    # the junctions of its window, from just after X to just before Y.
    window <- paste(start(sv$index), end(sv$index))
    for (i in unique(window)) {
      rows <- which(window == i)
      b <- bruteWindowSV(gb, start(sv$index)[rows[1]] - 1, width(sv$index)[rows[1]] + 2)
      expect_setequal(as.character(unlist(sv$tbreaks[rows])), b$tbreaks)
      expect_setequal(as.character(unlist(sv$qbreaks[rows])), b$qbreaks)
      expect_equal(as.character(range(unlist(sv$tbreaks[rows]))), b$tregion)
      expect_equal(as.character(range(unlist(sv$qbreaks[rows]))), b$qregion)
    }
  }
  # Adjacent ranges give breakpoint regions of width zero.
  sv <- findSVs(adjacent(all30))
  expect_true(all(width(unlist(sv$tbreaks)) == 0))
  expect_true(all(width(unlist(sv$qbreaks)) == 0))
})

test_that("the inversions of a double inversion are between its interleaved breakpoints", {
  # Target X A B C Y, query X b c A Y: one inversion between X|A and B|C on
  # the target genome (A and B) and between X|b and c|A on the query genome
  # (b and c); the other between A|B and C|Y (B and C), and between b|c and
  # A|Y (c and A).
  sv <- findSVs(exampleDoubleInversion1)
  expect_equal(sv$name, c("Dbl b c A", "Dbl b c A"))
  expect_equal(as.character(granges(sv)), c("chrA:200-390:-", "chrA:300-490:-"))
  expect_equal(as.character(sv$query),    c("chrB:200-390",   "chrB:300-490"))
  expect_equal(as.character(sv$tbreaks[[1]]), c("chrA:191-199", "chrA:391-399"))
  expect_equal(as.character(sv$tbreaks[[2]]), c("chrA:291-299", "chrA:491-499"))
  expect_equal(as.character(sv$qbreaks[[1]]), c("chrB:191-199", "chrB:391-399"))
  expect_equal(as.character(sv$qbreaks[[2]]), c("chrB:291-299", "chrB:491-499"))
  expect_equal(score(sv), c(191L, 191L))
  # Twin inversions share their middle breakpoint region.
  sv <- findSVs(exampleTwinInversions)
  expect_equal(sv$name, c("Twi a b", "Twi a b"))
  expect_equal(as.character(granges(sv)), c("chrA:200-290:-", "chrA:300-390:-"))
  expect_equal(as.character(sv$tbreaks[[1]][2]), as.character(sv$tbreaks[[2]][1]))
  expect_equal(as.character(sv$qbreaks[[1]][2]), as.character(sv$qbreaks[[2]][1]))
})

test_that("removeSVs() removes the ranges of the whole pattern", {
  sv <- findSVs(exampleDoubleInversion1)
  expect_length(removeSVs(exampleDoubleInversion1, sv), 1)
  # Also when given one of its inversions only
  expect_length(removeSVs(exampleDoubleInversion1, sv[2]), 1)
  expect_error(removeSVs(exampleDoubleInversion2[-1], sv), "does not match")
})

test_that("a transposition is one structural variant, seen at its payload region, at its site, or both", {
  breaks <- function(grl) as.character(grl[[1]])
  # Payload region only: the moved range is alone on its query sequence.
  # The target ranges are adjacent.
  sv <- findSVs(exampleTranslocation)
  expect_equal(as.character(sv), "chrA:201-300:+")
  expect_equal(as.character(sv$query), "chrC:201-300")
  expect_equal(as.character(sv$type), "Tra")
  expect_equal(sv$name, "Tra A")
  expect_equal(breaks(sv$tbreaks), c("chrA:201-200", "chrA:301-300"))
  expect_equal(breaks(sv$qbreaks), "chrB:201-300")
  expect_equal(findSVs(exampleTranslocation2)$name, "Tra a")
  # Site only, in the swapped object
  sv <- findSVs(swap(exampleTranslocation, sort = TRUE))
  expect_equal(as.character(sv), "chrC:201-300:+")
  expect_equal(breaks(sv$tbreaks), "chrB:201-300")
  expect_equal(breaks(sv$qbreaks), c("chrA:201-200", "chrA:301-300"))
  # Both: target X Y U A V, query X A Y U V.  The junctions are sorted along
  # each genome.
  gb <- permutationVectorToGBreaks(c(1, 3, 4, 2, 5))
  q  <- gb$query
  sv <- findSVs(gb)
  expect_equal(start(sv$index), 4)
  expect_equal(sv$name, "Tra A")
  expect_equal(breaks(sv$tbreaks), c(bruteGap(gb[1], gb[2]), bruteGap(gb[3], gb[4]),
                                     bruteGap(gb[4], gb[5])))
  expect_equal(breaks(sv$qbreaks), c(bruteGap(q[1], q[4]), bruteGap(q[4], q[2]),
                                     bruteGap(q[3], q[5])))
})

test_that("a swap of two neighbours of the same size is one transposition", {
  # Target X A B Y, query X B A Y: either A or B can be seen as moved over
  # the other, and neither is smaller.
  gb <- permutationVectorToGBreaks(c(1, 3, 2, 4))
  for (reading in list(list(gb = gb, strand = "+"), list(gb = otherReading(gb), strand = "-"))) {
    sv <- findSVs(reading$gb)
    expect_length(sv, 1)
    expect_equal(as.character(sv$index), "2-3")
    expect_equal(sv$name, "Tra B A")
    expect_equal(as.character(strand(sv)), reading$strand)
    # The junctions are those of the window X A B Y.
    b <- bruteWindowSV(reading$gb, 1, 4)
    expect_equal(as.character(granges(sv), ignore.strand = TRUE), b$target)
    expect_equal(as.character(sv$query), b$query)
    expect_equal(as.character(sv$tbreaks[[1]]), b$tbreaks)
    expect_equal(as.character(sv$qbreaks[[1]]), b$qbreaks)
  }
  expect_length(removeSVs(gb, findSVs(gb)), 1)
  # At the end of a sequence (target X A B, query X B A), the junctions with
  # the missing flank are missing.
  gb <- permutationVectorToGBreaks(c(1, 3, 2))
  sv <- findSVs(gb)
  expect_equal(as.character(sv$index), "2-3")
  expect_equal(sv$name, "Tra B A")
  expect_equal(as.character(sv$tbreaks[[1]]), bruteJunctions(gb, 1:3))
  expect_equal(as.character(sv$qbreaks[[1]]), bruteJunctions(gb$query, c(1, 3, 2)))
})

# Narrow range `i` of `gb` to `w` bases on both genomes.
narrow <- function(gb, i, w = 30) {
  gb[i]       <- resize(gb[i], w)
  gb$query[i] <- resize(gb$query[i], w)
  gb
}

test_that("of two exchanged neighbours, the smaller one is the moved range", {
  # Target X A B Y, query X B A Y, with A or B narrower than the other.
  swapped2 <- permutationVectorToGBreaks(c(1, 3, 2, 4))
  for (small in 2:3) {
    gb <- narrow(swapped2, small)
    for (reading in list(list(gb = gb, strand = "+"), list(gb = otherReading(gb), strand = "-"))) {
      sv <- findSVs(reading$gb)
      expect_length(sv, 1)
      expect_equal(start(sv$index), small)
      expect_equal(width(sv$index), 1)
      expect_equal(width(sv), 30)
      expect_equal(width(sv$query), 30)
      expect_equal(sv$name, "Tra A")
      expect_equal(as.character(strand(sv)), reading$strand)
      # The junctions are still those of the window X A B Y.
      b <- bruteWindowSV(reading$gb, 1, 4)
      expect_equal(as.character(sv$tbreaks[[1]]), b$tbreaks)
      expect_equal(as.character(sv$qbreaks[[1]]), b$qbreaks)
      # Removing the smaller range leaves the larger one colinear with the
      # flanks.
      expect_length(removeSVs(reading$gb, sv), 1)
    }
    # The same range is the moved one when the genomes are swapped.
    sv <- findSVs(swap(gb, sort = TRUE))
    expect_equal(as.character(sv$query), as.character(granges(gb[small]), ignore.strand = TRUE))
  }
  # After coalescing, a range that moved over several is exchanged with one
  # larger range: target X Y U A V, query X A Y U V.
  gb <- coalesce_contigs(permutationVectorToGBreaks(c(1, 3, 4, 2, 5)))
  sv <- findSVs(gb)
  expect_equal(as.character(sv$index), "3")
  expect_equal(sv$name, "Tra A")
  expect_length(removeSVs(gb, sv), 1)
  # The size is the width on both genomes: a range that is narrower on one
  # genome and wider on the other by the same number of bases is not smaller.
  gb <- swapped2
  gb[2]       <- resize(gb[2], 30)
  gb$query[3] <- resize(gb$query[3], 30)
  expect_equal(findSVs(gb)$name, "Tra B A")
})

test_that("exchanged ranges can be apart on one of the genomes", {
  # Target X A B Y, query X B Z A Y, with Z on another target sequence: each
  # of A and B is a flank of the payload region of the other.
  gb <- GBreaks(target = GRanges(c("chrA:100-189:+", "chrA:200-229:+", "chrA:300-389:+",
                                   "chrA:400-489:+", "chrC:100-189:+")),
                query  = GRanges(c("chrB:100-189",   "chrB:400-429",   "chrB:200-289",
                                   "chrB:500-589",   "chrB:300-389")))
  sv <- findSVs(gb)
  expect_equal(as.character(granges(sv)), "chrA:200-229:+")
  expect_equal(sv$name, "Tra A")
  # In the swapped object, each is a flank of the site of the other.
  sv <- findSVs(swap(gb, sort = TRUE))
  expect_equal(as.character(sv$query), "chrA:200-229")
  # The other range is found once the first is removed.
  sv <- iterateSVs(gb)
  expect_equal(as.character(granges(sv)), c("chrA:200-229:+", "chrC:100-189:+"))
  expect_length(metadata(sv)$remaining, 1)
  # With the same size, both are reported.
  expect_equal(as.character(granges(findSVs(narrow(gb, 3)))), c("chrA:200-229:+", "chrA:300-329:+"))
})

test_that("in a chain of exchanged ranges, the ranges without smaller partner are moved", {
  # Target X A B C Y, query X B Y, with A C on another sequence: A and B are
  # exchanged, and so are B and C.
  chain <- function(wA, wB, wC) {
    gb <- GBreaks(target = GRanges(c("chrA:100-189:+", "chrA:200-289:+", "chrA:300-389:+",
                                     "chrA:400-489:+", "chrA:500-589:+")),
                  query  = GRanges(c("chrB:100-189",   "chrD:100-189",   "chrB:200-289",
                                     "chrD:200-289",   "chrB:300-389")))
    narrow(narrow(narrow(gb, 2, wA), 3, wB), 4, wC)
  }
  moved <- function(gb) start(findSVs(gb)$index)
  expect_equal(moved(chain(10, 50, 90)), 2)
  expect_equal(moved(chain(90, 10, 50)), 3)
  expect_equal(moved(chain(10, 90, 10)), c(2, 4))
  expect_equal(moved(chain(50, 50, 50)), 2:4)
  # Whatever the sizes, the iterations explain everything.
  for (w in list(c(10, 50, 90), c(90, 10, 50), c(10, 90, 10), c(50, 50, 50)))
    expect_length(metadata(iterateSVs(chain(w[1], w[2], w[3])))$remaining, 1)
})

test_that("the names of transpositions are relative to the flanks", {
  sv <- function(v, reading = identity) findSVs(reading(permutationVectorToGBreaks(v)))
  # Moved: Tra A, on the strand of the moved range, which is that of the
  # flanks
  expect_equal(sv(c(1, 3, 4, 2, 5))$name, "Tra A")
  expect_equal(as.character(strand(sv(c(1, 3, 4, 2, 5)))), "+")
  expect_equal(as.character(strand(sv(c(1, 3, 4, 2, 5), otherReading))), "-")
  expect_equal(sv(c(1, 3, 4, 2, 5), otherReading)$name, "Tra A")
  # Moved and inverted: Tra a, on the strand of the moved range, opposite to
  # the flanks
  expect_equal(sv(c(1, 3, 4, -2, 5))$name, "Tra a")
  expect_equal(as.character(strand(sv(c(1, 3, 4, -2, 5)))), "-")
  expect_equal(sv(c(1, 3, 4, -2, 5), otherReading)$name, "Tra a")
  expect_equal(as.character(strand(sv(c(1, 3, 4, -2, 5), otherReading))), "+")
  # Flanks on opposite strands at the payload region (U V, plus strand) and
  # at the site (X Y, minus strand): target X Y U A V, query Y A X U V.  The
  # moved range has the orientation of the flanks of one place only.
  # It is on the strand of the moved range.
  for (reading in list(identity, otherReading, \(gb) swap(gb, sort = TRUE))) {
    g <- reading(permutationVectorToGBreaks(c(-3, -1, 4, 2, 5)))
    x <- findSVs(g)
    expect_equal(as.character(x$type), "Tra")
    expect_equal(as.character(strand(x)), as.character(strand(g))[start(x$index)])
    expect_equal(x$name, "Tra Aa")
    # The same with the moved range on the other strand
    g <- reading(permutationVectorToGBreaks(c(-3, -1, 4, -2, 5)))
    x <- findSVs(g)
    expect_equal(as.character(strand(x)), as.character(strand(g))[start(x$index)])
    expect_equal(x$name, "Tra Aa")
  }
  expect_equal(as.character(strand(sv(c(-3, -1, 4, 2, 5)))), "+")
  expect_equal(as.character(strand(sv(c(-3, -1, 4, -2, 5)))), "-")
})

test_that("only unstranded ranges give transpositions without name", {
  # Target X Y U A V, query Y A X U V: flanks on opposite strands
  gb <- permutationVectorToGBreaks(c(-3, -1, 4, 2, 5))
  expect_equal(findSVs(gb)$name, "Tra Aa")
  # Unstranded moved range
  g <- gb; strand(g)[4] <- "*"
  expect_true(is.na(findSVs(g)$name[start(findSVs(g)$index) == 4]))
  # Stranded objects have no structural variant without name.
  expect_false(anyNA(findSVs(sims)$name))
  expect_false(anyNA(findSVs(all30)$name))
  expect_gt(sum(findSVs(sims)$name == "Tra Aa"), 5)
  # The names of transpositions are the same when the genomes are swapped.
  tra <- function(gb) { sv <- findSVs(gb); sort(sv$name[sv$type == "Tra"]) }
  expect_equal(tra(swap(sims, sort = TRUE)), tra(sims))
})

test_that("swapping the genomes swaps the structural variants", {
  # The two Dbl patterns are swapped into each other, and so are the Tpl
  # patterns; the types are unchanged.  The junctions of a transposition
  # are given in a different order.
  key <- function(sv, swapped = FALSE) {
    t <- as.character(granges(sv), ignore.strand = TRUE)
    q <- as.character(sv$query)
    tb <- vapply(as.list(sv$tbreaks), \(g) paste(sort(as.character(g)), collapse = " "), "")
    qb <- vapply(as.list(sv$qbreaks), \(g) paste(sort(as.character(g)), collapse = " "), "")
    if (swapped) sort(paste(sv$type, q, t, strand(sv), qb, tb))
    else         sort(paste(sv$type, t, q, strand(sv), tb, qb))
  }
  sv <- findSVs(sims)
  expect_equal(key(findSVs(swap(sims, sort = TRUE)), swapped = TRUE), key(sv))
  # The test is not void
  expect_gt(sum(sv$type == "Tra"), 100)
  expect_gt(sum(sv$type == "Inv"), 10)
  sv <- findSVs(all30)
  expect_equal(key(findSVs(swap(all30, sort = TRUE)), swapped = TRUE), key(sv))
})

test_that("the transpositions are the moved ranges of the payload regions and sites", {
  sv <- findSVs(sims)
  tp <- transpositionPlaces(sims)
  moved <- sort(unique(c(na.omit(tp$payload), na.omit(tp$site))))
  # The flanks of the places of each moved range: U and V of its payload
  # region, X and Y of its site.
  flanksOf <- function(a) {
    u <- which(tp$payload %in% a)
    x <- which(tp$site %in% a)
    c(u, u + 2, x, x + 1)
  }
  # Two moved ranges are exchanged when each is a flank of a place of the
  # other.  The larger one is not reported; the size of a range is its width
  # on both genomes.
  size <- width(sims) + width(sims$query)
  larger <- vapply(moved, \(a) {
    partners <- intersect(flanksOf(a), moved)
    partners <- partners[vapply(partners, \(b) a %in% flanksOf(b), TRUE)]
    any(size[partners] < size[a])
  }, TRUE)
  # A moved range that is larger than the ranges between its two places is
  # not reported either.  The ranges between the two places are those between
  # the site and the moved range on the target genome, and those between the
  # moved range and the junction of the flanks of its payload region on the
  # query genome.
  tseq <- as.character(seqnames(sims))
  qseq <- as.character(seqnames(sims$query))
  byQuery <- order(qseq, start(sims$query))
  qpos <- integer(length(sims))
  qpos[byQuery] <- seq_along(sims)
  crossed <- vapply(moved, \(a) {
    x <- which(tp$site %in% a)
    u <- which(tp$payload %in% a)
    onTarget <- onQuery <- FALSE
    if (length(x) == 1 && tseq[x] == tseq[a]) {
      between  <- if (x < a) (x + 1):(a - 1) else (a + 1):x
      onTarget <- size[a] > sum(size[between])
    }
    if (length(u) == 1 && qseq[u] == qseq[a]) {
      junction <- sort(qpos[c(u, u + 2)])
      between  <- if (qpos[a] < junction[1]) byQuery[(qpos[a] + 1):junction[1]]
                  else                       byQuery[junction[2]:(qpos[a] - 1)]
      onQuery  <- size[a] > sum(size[between])
    }
    onTarget || onQuery
  }, TRUE)
  # A swap of two neighbours of the same size is one structural variant that
  # covers two moved ranges.
  expect_equal(unlist(as(sv$index[sv$type == "Tra"], "IntegerList")), moved[!(larger | crossed)])
  # The test is not void.
  expect_gt(sum(larger), 10)
  expect_gt(sum(crossed & !larger), 0)
  expect_gt(sum(sv$name %in% "Tra B A"), 5)
})

test_that("a moved range larger than the ranges between its two places is not reported", {
  # Target X Y s A t W, query X A Y W; s and t are alone on other query
  # sequences.  A is seen at its site X Y only, and Y at no place: its query
  # neighbours A and W are apart on the target genome.
  object <- function(wA) {
    GBreaks(target = GRanges(c("chrA:100-189:+", "chrA:200-289:+", "chrA:300-329:+",
                               paste0("chrA:400-", 399 + wA, ":+"), "chrA:800-829:+", "chrA:900-989:+")),
            query  = GRanges(c("chrB:100-189",   paste0("chrB:", 300 + wA, "-", 389 + wA), "chrC:100-129",
                               paste0("chrB:200-", 199 + wA), "chrD:100-129", paste0("chrB:", 400 + wA, "-", 489 + wA))))
  }
  # A (90 bases) is smaller than Y and s together (120 bases): it is reported.
  sv <- findSVs(object(90))
  expect_equal(as.character(granges(sv)), "chrA:400-489:+")
  expect_equal(sv$name, "Tra A")
  # A (300 bases) is larger: it is not, on either genome.
  wide <- object(300)
  expect_length(findSVs(wide), 0)
  expect_length(findSVs(swap(wide, sort = TRUE)), 0)
  expect_length(metadata(iterateSVs(wide, scales = 0))$remaining, 6)
  # Without s and t, Y and A are exchanged, and Y is the smaller one.
  sv <- findSVs(wide[-c(3, 5)])
  expect_equal(as.character(granges(sv)), "chrA:200-289:+")
  expect_equal(sv$name, "Tra A")
  # The same once a scale has dropped s and t.
  sv <- iterateSVs(wide, scales = c(0, 50))
  moved <- sv[sv$type == "Tra"]
  expect_equal(as.character(granges(moved)), "chrA:200-289:+")
  expect_equal(moved$scale, 50)
  expect_length(metadata(sv)$remaining, 1)
})

test_that("the strand of the query ranges is ignored", {
  set.seed(1)
  expect_equal(findSVs(randomQueryStrands(sims)), findSVs(sims))
  expect_equal(findSVs(randomQueryStrands(all30)), findSVs(all30))
})

test_that("tol limits the gaps between the ranges of a structural variant", {
  # The gaps of exampleInversion are 19 and 9 bases wide on both genomes.
  expect_length(findSVs(exampleInversion, tol = 19), 1)
  expect_length(findSVs(exampleInversion, tol = 18), 0)
  # U and V are separated by 100 bases on the query genome.
  expect_length(findSVs(exampleTranslocation, tol = 100), 1)
  expect_length(findSVs(exampleTranslocation, tol = 99),  0)
})

test_that("unstranded ranges make no inversion, and transpositions without names", {
  expect_length(findSVs(unstrand(exampleInversion)), 0)
  sv <- findSVs(unstrand(exampleTranslocation))
  expect_equal(as.character(sv$type), "Tra")
  expect_equal(as.character(strand(sv)), "*")
  expect_true(is.na(sv$name))
})

test_that("objects without structural variants give empty results with the same columns", {
  columns <- c("query", "score", "type", "name", "tbreaks", "qbreaks", "index")
  for (gb in list(exampleColinear3, exampleColinear3[1], exampleColinear3[0], exampleInversion[1:2])) {
    sv <- findSVs(gb)
    expect_s4_class(sv, "GBreaks")
    expect_length(sv, 0)
    expect_equal(names(mcols(sv)), columns)
    expect_equal(levels(sv$type), c("Inv", "Tra", "Unx"))
    expect_s4_class(sv$tbreaks, "GRangesList")
  }
  expect_equal(names(mcols(findSVs(exampleInversion))), columns)
})

test_that("the score is the width on the target genome", {
  expect_equal(score(findSVs(exampleInversion)), 82L)
  for (sv in list(findSVs(sims), findSVs(jitterGaps(all30)), findSVs(exampleColinear3),
                  iterateSVs(exampleNestedInversions))) {
    expect_type(score(sv), "integer")
    expect_equal(score(sv), width(sv))
  }
  expect_equal(score(iterateSVs(exampleNestedInversions)), c(91L, 291L))
})

test_that("unsorted objects are refused", {
  expect_error(findSVs(rev(exampleInversion)), "sorted")
})

test_that("removing the structural variants coalesces their flanks", {
  expect_length(removeSVs(all30, findSVs(all30)), 1)
  expect_length(removeSVs(otherReading(all30), findSVs(otherReading(all30))), 1)
  gb <- permutationVectorToGBreaks(c(1, 3, 4, 2, 5))
  expect_length(removeSVs(gb, findSVs(gb)), 1)
  # Without structural variants, the object is only coalesced.
  expect_equal(removeSVs(exampleColinear3, findSVs(exampleColinear3)),
               coalesce_contigs(exampleColinear3))
  # With an index, the structural variants must come from findSVs() on the
  # same object.
  expect_error(removeSVs(exampleInversion, findSVs(exampleNestedInversions)), "does not match")
})

test_that("iterating reveals the structural variants that contain others", {
  sv <- iterateSVs(exampleNestedInversions)
  expect_equal(sv$iteration, 1:2)
  expect_equal(sv$name, c("Inv a", "Inv a"))
  # The first inversion has flanks on the minus strand, inside the second.
  expect_equal(as.character(strand(sv)), c("+", "-"))
  expect_null(sv$index)
  # The structural variants overlap: the second one contains the first one.
  expect_equal(as.character(granges(sv), ignore.strand = TRUE), c("chrA:300-390", "chrA:200-490"))
  expect_true(overlapsAny(granges(sv)[1], granges(sv)[2], type = "within", ignore.strand = TRUE))
  expect_equal(as.character(sv$tbreaks[[2]]), c("chrA:191-199", "chrA:491-499"))
  # Nothing remains to explain.
  expect_length(metadata(sv)$remaining, 1)
  # A transposition inside an inversion: target X A B C D Y, query X d b c a Y
  # (B and C were swapped, then A to D were inverted).
  sv <- iterateSVs(permutationVectorToGBreaks(c(1, -5, -3, -4, -2, 6)))
  expect_equal(sv$name, c("Tra B A", "Inv a"))
  expect_equal(as.character(strand(sv)), c("-", "-"))
  expect_equal(sv$iteration, 1:2)
  expect_length(metadata(sv)$remaining, 1)
})

test_that("iterations stop at maxIterations, with a warning", {
  expect_warning(sv <- iterateSVs(exampleNestedInversions, maxIterations = 1, scales = 0), "remain")
  expect_equal(sv$iteration, 1L)
  expect_length(metadata(sv)$remaining, 3)
})

test_that("iterating on objects without structural variants gives an empty result", {
  sv <- iterateSVs(exampleColinear3)
  expect_length(sv, 0)
  expect_equal(names(mcols(sv)),
               c("query", "score", "type", "name", "tbreaks", "qbreaks", "iteration", "scale"))
  expect_equal(metadata(sv)$remaining, coalesce_contigs(exampleColinear3))
  expect_equal(names(metadata(sv)), "remaining")
  expect_equal(levels(sv$type), c("Inv", "Tra", "Unx"))
})

# Scales.  An inversion whose two halves are kept apart by two short alignments
# that match no pattern: each of them is alone on its query sequence.
hiddenInversion <- permutationVectorToGBreaks(c(1, -3, 5, 6, -2, 4), qsplit = c(4, 1, 1))
hiddenInversion[3:4]       <- resize(hiddenInversion[3:4], 20)
hiddenInversion$query[3:4] <- resize(hiddenInversion$query[3:4], 20)

test_that("scales reveal the structural variants hidden by ranges that match no pattern", {
  sv <- iterateSVs(hiddenInversion, scales = 0)
  expect_length(sv, 0)
  expect_length(metadata(sv)$remaining, 6)
  sv <- iterateSVs(hiddenInversion, scales = c(0, 50))
  # The two dropped ranges are unexplained structural variants, reported
  # before the inversion that they were hiding.
  expect_equal(sv$name, c("Unx", "Unx", "Inv a"))
  expect_equal(as.character(sv$type), c("Unx", "Unx", "Inv"))
  expect_equal(sv$scale, c(50, 50, 50))
  expect_equal(sv$iteration, c(0L, 0L, 1L))
  expect_equal(as.character(granges(sv)), c("chrT1:300-319:+", "chrT1:400-419:+", "chrT1:200-589:-"))
  expect_equal(as.character(sv$query), c("chrQ2:100-119", "chrQ3:100-119", "chrQ1:200-389"))
  expect_equal(score(sv), c(20, 20, 390))
  expect_length(metadata(sv)$remaining, 1)
  expect_equal(names(metadata(sv)), "remaining")
  # A scale that drops nothing changes nothing.
  expect_length(iterateSVs(hiddenInversion, scales = c(0, 20)), 0)
  # When the first scale is above 0, ranges are dropped before the first iteration.
  expect_equal(iterateSVs(hiddenInversion, scales = 50)$name, c("Unx", "Unx", "Inv a"))
})

test_that("removeSVs() takes the structural variants of iterateSVs()", {
  # They have no index: the ranges that lie within them on the target genome
  # are removed, which leaves the ranges that remain after the iteration.
  sameAsRemaining <- function(gb, ...) {
    sv <- iterateSVs(gb, ...)
    removed <- removeSVs(gb, sv)
    remaining <- metadata(sv)$remaining
    expect_identical(as.character(granges(removed)), as.character(granges(remaining)))
    expect_identical(as.character(removed$query), as.character(remaining$query))
  }
  sameAsRemaining(exampleNestedInversions)
  sameAsRemaining(exampleDoubleInversion1)
  sameAsRemaining(hiddenInversion, scales = c(0, 50))
  for (gb in loadSimulations(20)) sameAsRemaining(gb, scales = c(0, 50))
  # Removing the unexplained structural variants only reveals the inversion
  # that they kept apart.
  sv <- iterateSVs(hiddenInversion, scales = c(0, 50))
  gb <- removeSVs(hiddenInversion, sv[sv$type == "Unx"])
  expect_length(gb, 3)
  expect_identical(findSVs(gb)$name, "Inv a")
})

test_that("unexplained structural variants have the junctions of the dropped ranges", {
  sv  <- iterateSVs(hiddenInversion, scales = c(0, 50))
  unx <- sv[sv$type == "Unx"]
  # On the target genome, the regions between each dropped range and its
  # neighbours in the object from which it was dropped: the two dropped
  # ranges share the region between them.
  expect_equal(as.character(unx$tbreaks[[1]]), c("chrT1:290-299", "chrT1:320-399"))
  expect_equal(as.character(unx$tbreaks[[2]]), c("chrT1:320-399", "chrT1:420-499"))
  # Each of them is alone on its query sequence.
  expect_equal(lengths(unx$qbreaks), c(0L, 0L))
  # Neighbours farther than tol are not adjacent.
  unx <- iterateSVs(hiddenInversion, scales = c(0, 50), tol = 50)
  expect_equal(unx$name, c("Unx", "Unx"))
  expect_equal(as.character(unlist(unx$tbreaks)), "chrT1:290-299")
  # A short range between two others on both genomes, on the other strand of
  # one of its neighbours only: no pattern explains it.  Its strand is its
  # own, and its junctions are on both genomes.
  gb <- GBreaks(target = GRanges(c("chrA:100-189:+", "chrA:200-219:-", "chrA:300-389:-")),
                query  = GRanges(c("chrB:100-189",   "chrB:200-219",   "chrB:300-389")))
  expect_length(iterateSVs(gb, scales = 0), 0)
  sv <- iterateSVs(gb, scales = c(0, 50))
  expect_equal(sv$name, "Unx")
  expect_equal(as.character(granges(sv)), "chrA:200-219:-")
  expect_equal(as.character(sv$query), "chrB:200-219")
  expect_equal(as.character(sv$tbreaks[[1]]), c("chrA:190-199", "chrA:220-299"))
  expect_equal(as.character(sv$qbreaks[[1]]), c("chrB:190-199", "chrB:220-299"))
  expect_length(metadata(sv)$remaining, 2)
  # The first and the last ranges of a sequence have one junction.
  gb <- GBreaks(target = GRanges(c("chrA:100-119:+", "chrA:200-289:+", "chrA:300-319:+")),
                query  = GRanges(c("chrB:300-319",   "chrB:200-289",   "chrB:100-119")))
  expect_length(iterateSVs(gb, scales = 0), 0)
  sv <- iterateSVs(gb, scales = c(0, 50))
  expect_equal(sv$name, c("Unx", "Unx"))
  expect_equal(as.character(unlist(sv$tbreaks)), c("chrA:120-199", "chrA:290-299"))
  # In query order, the dropped ranges are the last and the first.
  expect_equal(as.character(unlist(sv$qbreaks)), c("chrB:290-299", "chrB:120-199"))
})

test_that("with the default scale, nothing is dropped", {
  sv <- iterateSVs(exampleNestedInversions)
  expect_equal(sv$scale, c(0, 0))
  expect_false(any(sv$type == "Unx"))
})

test_that("structural variants narrower than a scale are found at the lower scales", {
  # Inversions of 91 and 291 bases.  At scale 1000, the range that remains is
  # narrower, but it is alone on its sequence on both genomes: it keeps no
  # ranges apart, and is not dropped.
  sv <- iterateSVs(exampleNestedInversions, scales = c(0, 1000))
  expect_equal(sv$name, c("Inv a", "Inv a"))
  expect_equal(sv$scale, c(0, 0))
  expect_equal(sv$iteration, c(1L, 2L))
  expect_equal(as.character(granges(metadata(sv)$remaining)), "chrA:100-590:+")
})

test_that("a range alone on its sequence on one genome only is dropped", {
  # Two neighbours on the target genome, each alone on its query sequence
  gb <- GBreaks(target = GRanges(c("chrA:100-189:+", "chrA:200-289:+")),
                query  = GRanges(c("chrB:100-189",   "chrC:100-189")))
  sv <- iterateSVs(gb, scales = c(0, 1000))
  expect_equal(sv$name, c("Unx", "Unx"))
  expect_length(metadata(sv)$remaining, 0)
  # They share the region between them on the target genome, and have none
  # on the query genome.
  expect_equal(as.character(unlist(sv$tbreaks)), c("chrA:190-199", "chrA:190-199"))
  expect_equal(lengths(sv$qbreaks), c(0L, 0L))
  # After one is dropped, the other would be alone, but both are dropped at
  # the same scale.
  expect_equal(sv$scale, c(1000, 1000))
})

test_that("iterating at several scales follows its definition", {
  # Definition: at each scale, coalesce, drop the ranges narrower than the
  # scale on either genome, and iterate at scale 0 on the rest.
  # as.character() omits the strand of objects that are entirely unstranded.
  txt <- function(gr) {
    if (length(gr) == 0) return(character(0))
    paste0(seqnames(gr), ":", start(gr), "-", end(gr), ":", strand(gr))
  }
  describe <- function(sv)
    paste(sv$scale, sv$iteration, txt(sv), txt(sv$query), sv$name)
  # The gaps between a range and its neighbours on one genome
  gaps <- function(r) {
    df  <- asTable(r)
    ord <- order(df$seq, df$start)
    out <- rep(list(character(0)), nrow(df))
    for (k in seq_along(ord)[-1]) {
      a <- ord[k - 1]
      b <- ord[k]
      if (df$seq[a] != df$seq[b]) next
      gap <- bruteGapRows(df, a, b)
      out[[a]] <- c(out[[a]], gap)
      out[[b]] <- c(out[[b]], gap)
    }
    vapply(out, paste, "", collapse = ",")
  }
  reference <- function(gb, scales) {
    found <- unexplained <- character(0)
    for (scale in scales) {
      gb <- coalesce_contigs(gb)
      # A range alone on its sequence on both genomes is not dropped.
      ntarget <- ave(seq_along(gb), as.character(seqnames(gb)), FUN = length)
      nquery  <- ave(seq_along(gb), as.character(seqnames(gb$query)), FUN = length)
      small <- (width(gb) < scale | width(gb$query) < scale) & !(ntarget == 1 & nquery == 1)
      unexplained <- c(unexplained, paste(scale, 0, txt(gb), txt(gb$query), "Unx",
                                          gaps(gb), gaps(gb$query))[small])
      gb <- gb[!small]
      sv <- iterateSVs(gb, scales = 0)
      gb <- metadata(sv)$remaining
      sv$scale <- rep(scale, length(sv))
      found <- c(found, describe(sv))
    }
    list(found = found, unexplained = unexplained, remaining = txt(gb))
  }
  breaks <- function(grl) vapply(as.list(grl), \(g) paste(as.character(g), collapse = ","), "")
  set.seed(1)
  scales <- c(0, 20, 40, 60, 80, 200)
  above0 <- withBreaks <- 0
  for (gb in loadSimulations(20)) {
    # Simulated blocks all have the same width: narrow them at random.
    w <- sample(c(10, 30, 50, 70, 90), length(gb), replace = TRUE)
    gb <- resize(gb, w)
    gb$query <- resize(gb$query, w)
    all <- iterateSVs(gb, scales = scales)
    ref <- reference(gb, scales)
    unx <- all[all$type == "Unx"]
    sv  <- all[all$type != "Unx"]
    expect_equal(describe(sv), ref$found)
    expect_equal(txt(metadata(all)$remaining), ref$remaining)
    # The unexplained structural variants are the dropped ranges, with the
    # gaps between them and their neighbours on each genome.
    expect_equal(paste(describe(unx), breaks(unx$tbreaks), breaks(unx$qbreaks)), ref$unexplained)
    expect_true(all(width(unx) < unx$scale | width(unx$query) < unx$scale))
    above0     <- above0 + sum(sv$scale > 0)
    withBreaks <- withBreaks + sum(lengths(unx$tbreaks) > 0 & lengths(unx$qbreaks) > 0)
  }
  # Structural variants are found at the scales above 0 too, and unexplained
  # ones have breakpoint regions on both genomes.
  expect_gt(above0, 0)
  expect_gt(withBreaks, 10)
})

test_that("unexplained structural variants are the same when the genomes are swapped", {
  set.seed(2)
  txt <- function(gr) paste0(seqnames(gr), ":", start(gr), "-", end(gr))
  breaks <- function(grl) vapply(as.list(grl), \(g) paste(as.character(g), collapse = ","), "")
  n <- 0
  for (gb in loadSimulations(20)) {
    w <- sample(c(10, 30, 50, 70, 90), length(gb), replace = TRUE)
    gb <- resize(gb, w)
    gb$query <- resize(gb$query, w)
    a <- iterateSVs(gb, scales = c(0, 40, 80))
    b <- iterateSVs(swap(gb, sort = TRUE), scales = c(0, 40, 80))
    a <- a[a$type == "Unx"]
    b <- b[b$type == "Unx"]
    expect_setequal(paste(a$scale, txt(a), txt(a$query), strand(a), breaks(a$tbreaks), breaks(a$qbreaks)),
                    paste(b$scale, txt(b$query), txt(b), strand(b), breaks(b$qbreaks), breaks(b$tbreaks)))
    n <- n + length(a)
  }
  # The test is not void.
  expect_gt(n, 10)
})

test_that("the number of iterations is limited at each scale", {
  expect_warning(sv <- iterateSVs(exampleNestedInversions, maxIterations = 1, scales = c(0, 50)),
                 "1 iterations at scale 0")
  # The search goes on at the next scale, even if nothing is dropped.
  expect_equal(sv$scale, c(0, 50))
  expect_equal(sv$iteration, c(1L, 1L))
  expect_length(metadata(sv)$remaining, 1)
})

test_that("wrong scales are refused", {
  for (scales in list(-1, c(10, 0), c(0, 0), NA_real_, "a", numeric(0)))
    expect_error(iterateSVs(exampleInversion, scales = scales), "increasing order")
})

test_that("ranges that overlap are not neighbours, and give a warning", {
  # An inverted segment in two pieces, as in a one-to-many alignment where
  # the two pieces overlap by five bases on the query genome.
  gb <- permutationVectorToGBreaks(c(1, -3, -2, 4))
  expect_identical(iterateSVs(gb, scales = 0)$name, "Inv a")
  overlapping <- gb
  end(overlapping$query[3]) <- start(overlapping$query[2]) + 4L
  msg <- "overlap on the query genome: the patterns are those of a one-to-one alignment"
  expect_warning(sv <- findSVs(overlapping), msg)
  expect_length(sv, 0)
  # One warning, however many iterations
  w <- capture_warnings(sv <- iterateSVs(overlapping, scales = 0))
  expect_length(w, 1)
  expect_match(w, msg)
  expect_length(sv, 0)
  expect_warning(findWindows(overlapping), msg)
  # Both genomes
  both <- overlapping
  end(both[1]) <- start(both[2])
  expect_warning(findSVs(both), "overlap on the target and query genomes")
  # Zero-width ranges overlap nothing.
  zw <- GBreaks(target = GRanges(c("chrA:100-199", "chrA:200-199", "chrA:200-299")),
                query  = GRanges(c("chrB:100-199", "chrB:200-199", "chrB:200-299")),
                strand = c("+", "+", "+"))
  expect_no_warning(findSVs(zw))
})
