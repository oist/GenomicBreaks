# Generates R/sysdata.rda, the internal data of the package:
# `tripleInversionPatterns`, the patterns of triple inversions matched by
# findSVs(), and `patternInversions`, the simple inversions that make each
# pattern (see the end of this file).  Run from the root of the repository
# with
#
#   Rscript data-raw/StructuralVariantPatterns.R
#
# A window is made of k central ranges between two flanks, X and Y, that did
# not move relative to each other.  It is written as a vector of integers, one
# per range in query order: X is 1, the central ranges are 2 to k + 1 in
# target order, Y is k + 2, and a range on the minus strand is negative (in
# the names of the patterns, lower case).  A junction is the place between
# two consecutive ranges of a genome; it is a breakpoint when the two ranges
# are not colinear.
#
# The distance of a window is the smallest number of rearrangements that make
# it from the colinear window.  It is computed by applying all rearrangements
# to the colinear window, then to each window obtained, and so on (a
# breadth-first search), starting from the colinear window and from its full
# reversal (the same genome read on its other strand), with two sets of
# rearrangements:
#   - inversions of any segment;
#   - the same, plus transpositions of a segment of any length, inverted or
#     not, each counting as one rearrangement, like an inversion.
# The searches stop at the distances needed here (3 and 2).
#
# Patterns are kept when they:
#   1. have all k + 1 junctions broken (coalesced input);
#   2. need exactly 3 inversions;
#   3. can not be explained by 2 rearrangements when transpositions are allowed;
#   4. do not split into independent rearrangements (no prefix or suffix of
#      the central ranges that is a set of consecutive ranges of the target);
#   5. have their three inversions linked by partial overlaps in every
#      shortest series of inversions that makes them: at least 2 of the 3
#      pairs of inversions overlap partially (they are neither disjoint nor
#      nested), compared by the positions of the window that they invert.
# Three inversions break at most 6 junctions, so k ranges from 3 to 5.  No
# window of 3 central ranges is kept.

key <- function(p) paste(p, collapse = ",")

invertSegment <- function(p, i, j) {
  p[i:j] <- -rev(p[i:j])
  p
}

# All the windows one rearrangement away from p.  `lo` and `hi` bound the
# positions that inversions can act on.
neighbours <- function(p, transpositions = FALSE, lo = 1, hi = length(p)) {
  n <- length(p)
  out <- list()
  for (i in lo:hi) for (j in i:hi) out[[length(out) + 1]] <- invertSegment(p, i, j)
  if (transpositions) {
    for (i in seq_len(n)) for (L in seq_len(n - i + 1)) {
      idx  <- i:(i + L - 1)
      seg  <- p[idx]
      rest <- p[-idx]
      for (s in list(seg, -rev(seg))) for (k in 0:length(rest)) {
        if (k == i - 1 && identical(s, seg)) next
        out[[length(out) + 1]] <- append(rest, s, after = k)
      }
    }
  }
  out
}

# Distances from the colinear window, up to `radius`, in an environment keyed
# by key().  With fixedFlanks = TRUE, the flanks can not move and only the
# identity is colinear: this is the usual setting of the studies of
# inversion distances (Hannenhalli and Pevzner, 1999), used here to check the
# results.
distanceBall <- function(n, radius, transpositions = FALSE, fixedFlanks = FALSE) {
  ident <- seq_len(n)
  goals <- if (fixedFlanks) list(ident) else list(ident, -rev(ident))
  lo <- if (fixedFlanks) 2 else 1
  hi <- if (fixedFlanks) n - 1 else n
  dist <- new.env(hash = TRUE, size = 1e6L)
  for (g in goals) dist[[key(g)]] <- 0L
  frontier <- goals
  for (d in seq_len(radius)) {
    nextFrontier <- list()
    for (p in frontier) for (m in neighbours(p, transpositions, lo, hi)) {
      km <- key(m)
      if (is.null(dist[[km]])) {
        dist[[km]] <- d
        nextFrontier[[length(nextFrontier) + 1]] <- m
      }
    }
    frontier <- nextFrontier
  }
  dist
}

getDistance <- function(dist, p) {
  d <- dist[[key(p)]]
  if (is.null(d)) NA_integer_ else d
}

permutations <- function(x) {
  if (length(x) <= 1) return(list(x))
  unlist(lapply(seq_along(x), \(i) lapply(permutations(x[-i]), \(q) c(x[i], q))),
         recursive = FALSE)
}

# All windows of k central ranges, flanks on the plus strand
allWindows <- function(k) {
  core <- permutations(seq_len(k) + 1)
  signs <- as.matrix(expand.grid(rep(list(c(1L, -1L)), k)))
  unlist(lapply(core, \(q) lapply(seq_len(nrow(signs)), \(s) c(1L, as.integer(q * signs[s, ]), k + 2L))),
         recursive = FALSE)
}

# Number of junctions of the window that are breakpoints
brokenJunctions <- function(p) sum(diff(p) != 1)

decomposable <- function(p) {
  k <- length(p) - 2
  central <- abs(p[-c(1, length(p))])
  for (m in seq_len(k - 1)) {
    if (identical(sort(central[seq_len(m)]), seq_len(m) + 1L)) return(TRUE)
    if (identical(sort(central[-seq_len(m)]), seq_len(k - m) + m + 1L)) return(TRUE)
  }
  FALSE
}

# Do two inversions, given by the first and last positions of the window that
# they invert, overlap partially?
overlapPartially <- function(a, b) {
  disjoint <- a[2] < b[1] || b[2] < a[1]
  nested   <- (a[1] <= b[1] && b[2] <= a[2]) || (b[1] <= a[1] && a[2] <= b[2])
  !(disjoint || nested)
}

# Smallest number of pairs of inversions that overlap partially, among the
# shortest series of inversions that make the window
minPartialOverlaps <- function(p, dist) {
  n <- length(p)
  explore <- function(p, chosen) {
    d <- getDistance(dist, p)
    if (d == 0) {
      pairs <- utils::combn(length(chosen), 2, simplify = FALSE)
      return(sum(vapply(pairs, \(ij) overlapPartially(chosen[[ij[1]]], chosen[[ij[2]]]), logical(1))))
    }
    best <- Inf
    for (i in seq_len(n)) for (j in i:n) {
      m <- invertSegment(p, i, j)
      if (identical(getDistance(dist, m), d - 1L))
        best <- min(best, explore(m, c(chosen, list(c(i, j)))))
    }
    best
  }
  explore(p, list())
}

# Permutation vector of a window written in query order (see
# permutationVector()): for each range in target order, its signed rank in
# query order.
toPermutationVector <- function(p) {
  v <- integer(length(p))
  v[abs(p)] <- as.integer(sign(p)) * seq_along(p)
  v
}

# Swapping the genomes gives the inverse permutation
inversePermutation <- function(p) toPermutationVector(p)

# Name in the notation of the help pages: same as patternName() in
# R/windowPatterns.R, applied to the permutation vector.
windowName <- function(p) {
  k <- length(p) - 2
  rangeNames <- c("X", LETTERS[seq_len(k)], "Y")
  paste(ifelse(p > 0, rangeNames[abs(p)], tolower(rangeNames[abs(p)])), collapse = " ")
}

# The checks of this script test the enumeration, with its search functions,
# each time that it is run.  What findSVs() needs from the two tables is tested
# in tests/testthat (test-structuralVariantPatterns.R and test-findSVs.R).

# Check: number of windows of n central ranges at distance 1, 2 and 3, with
# fixed flanks and inversions only, against the formulas of Ernst et al. (2023,
# "Enumerating signed permutations by reversal distance"), where these windows
# are called framed signed permutations and their distance reversal distance.
for (n in 3:5) {
  std <- distanceBall(n + 2, 3, fixedFlanks = TRUE)
  d <- vapply(allWindows(n), \(p) getDistance(std, p), integer(1))
  expected <- c(n * (n + 1) / 2,
                n * (n - 1) * (n + 1)^2 / 6,
                n^2 * (n - 1) * (n + 1) * (n + 2) * (7 * n - 11) / 144)
  stopifnot(identical(as.numeric(tabulate(d[!is.na(d) & d > 0], 3)), expected))
}

selected <- list()
for (k in 3:5) {
  n <- k + 2
  inv <- distanceBall(n, 3)
  tra <- distanceBall(n, 2, transpositions = TRUE)
  std <- distanceBall(n, 3, fixedFlanks = TRUE)
  windows <- Filter(\(p) brokenJunctions(p) == k + 1, allWindows(k))
  dinv <- vapply(windows, \(p) getDistance(inv, p), integer(1))
  # Check: same distances as in the standard setting
  stopifnot(identical(dinv, vapply(windows, \(p) getDistance(std, p), integer(1))))
  triple <- windows[!is.na(dinv) & dinv == 3]
  keep <- Filter(\(p) is.na(getDistance(tra, p)) && !decomposable(p) && minPartialOverlaps(p, inv) >= 2,
                 triple)
  message(sprintf("k = %d: %d coalesced windows, %d need 3 inversions, %d kept",
                  k, length(windows), length(triple), length(keep)))
  # Checks against the first enumeration (Python prototype)
  stopifnot(length(windows) == c(25, 208, 2121)[k - 2],
            length(triple)  == c(21,  55,   35)[k - 2],
            length(keep)    == c( 0,   8,   18)[k - 2])
  selected <- c(selected, keep)
}

# Check: the set does not change when the genomes are swapped
keys <- vapply(selected, key, "")
stopifnot(all(vapply(selected, \(p) key(inversePermutation(p)) %in% keys, logical(1))))

# The patterns of triple overlapping inversions, as permutation vectors read
# with the flanks on the plus strand (see R/windowPatterns.R), named in query
# order: first the 8 of 4 central ranges, then the 18 of 5 central ranges.
tripleInversionPatterns <- lapply(selected, toPermutationVector)
names(tripleInversionPatterns) <- vapply(selected, windowName, "")

# The simple inversions of each pattern ---------------------------------

# findSVs() reports one inversion per row, with its breakpoint regions.  Each
# pattern is therefore resolved into the inversions of its shortest series of
# inversions, and each inversion is described by the junctions of the window
# where its breakpoints are: junction i is between the i-th and the (i + 1)-th
# range of the window, in target order (`t`) or in query order, read in the
# direction of the flanks (`q`).
#
# A range has a start and an end, in the orientation of the target genome.  A
# junction joins the range end on its left to the range end on its right.  An
# inversion breaks two junctions and makes two new ones.
#  - A junction that it breaks is a junction of the target genome, or a
#    junction made by an earlier inversion of the series (the two inversions
#    then share a breakpoint).  The unaligned region of such a junction is
#    made of parts of the unaligned regions of the two target junctions of
#    the range ends that it joins, so the breakpoint is in one of these two
#    target junctions.
#  - A junction that it makes is a junction of the query genome, or is broken
#    by a later inversion; it is then in one of the two query junctions of the
#    range ends that it joins.
# When a pattern has several shortest series of inversions, the junctions kept
# for each inversion are those that are compatible with all of them.
#
# Result: in the patterns where no two inversions share a breakpoint (X a Y,
# the two double inversions and the 18 triple inversions of 5 central ranges),
# each inversion has two junctions on each genome, and each junction belongs
# to one inversion.  In X a b Y (two series), the two inversions share the
# middle junction on each genome.  In the 8 triple inversions of 4 central
# ranges (one series each), the 6 breakpoints fall in 5 junctions: one
# inversion has two junctions on each genome, one has two on the target genome
# and three on the query genome, and one has three and two; their shared
# breakpoint is in one of the two junctions that they have in common.

# The range end on the left and on the right of a range of the window, read in
# query order: "2s" is the start of range 2, "2e" its end.
leftEnd  <- function(x) paste0(abs(x), if (x > 0) "s" else "e")
rightEnd <- function(x) paste0(abs(x), if (x > 0) "e" else "s")
# A junction, as the two range ends that it joins, and the junctions of a
# window, in its order.
junction  <- function(a, b) paste(sort(c(rightEnd(a), leftEnd(b))), collapse = "-")
junctions <- function(p) vapply(seq_len(length(p) - 1), \(i) junction(p[i], p[i + 1]), "")

# All the shortest series of inversions of central segments that turn the
# target arrangement into the window p (in query order): for each inversion,
# the junctions that it breaks and those that it makes.
shortestSeries <- function(p) {
  n <- length(p)
  for (d in 1:3) {
    found <- list()
    explore <- function(s, left, steps) {
      if (left == 0) {
        if (identical(s, p)) found[[length(found) + 1]] <<- steps
        return(invisible())
      }
      for (i in 2:(n - 1)) for (j in i:(n - 1)) {
        m <- invertSegment(s, i, j)
        step <- list(broken = c(junction(s[i - 1], s[i]), junction(s[j], s[j + 1])),
                     made   = c(junction(m[i - 1], m[i]), junction(m[j], m[j + 1])))
        explore(m, left - 1, c(steps, list(step)))
      }
    }
    explore(seq_len(n), d, list())
    if (length(found) > 0) return(found)
  }
  stop("No series of 3 inversions or fewer.")
}

# The junctions of the window where the breakpoints of each inversion of a
# series can be.  A junction of the window is kept as it is; another one,
# made or broken by the series only, is replaced by the junctions of the
# window that hold one of its range ends.
seriesInversions <- function(steps, p) {
  target <- junctions(seq_along(p))
  query  <- junctions(p)
  locate <- function(a, windowJunctions) {
    if (a %in% windowJunctions) return(match(a, windowJunctions))
    ends <- strsplit(a, "-")[[1]]
    which(vapply(strsplit(windowJunctions, "-"), \(j) any(ends %in% j), logical(1)))
  }
  lapply(steps, \(step) list(t = sort(unique(unlist(lapply(step$broken, locate, target)))),
                             q = sort(unique(unlist(lapply(step$made,   locate, query))))))
}

# The inversions of a window: the junctions compatible with every shortest
# series.  The inversions of two series are paired so that each pair shares
# two junctions or more on each genome.
inversionsOfWindow <- function(p) {
  series <- lapply(shortestSeries(p), seriesInversions, p)
  inversions <- series[[1]]
  for (other in series[-1]) {
    pairings <- Filter(\(o) all(mapply(\(a, b) length(intersect(a$t, b$t)) >= 2 &&
                                                  length(intersect(a$q, b$q)) >= 2,
                                       inversions, other[o])),
                       permutations(seq_along(other)))
    stopifnot(length(pairings) == 1)
    inversions <- mapply(\(a, b) list(t = intersect(a$t, b$t), q = intersect(a$q, b$q)),
                         inversions, other[pairings[[1]]], SIMPLIFY = FALSE)
  }
  inversions[order(vapply(inversions, \(x) min(x$t), 1L), vapply(inversions, \(x) max(x$t), 1L))]
}

# The patterns of R/structuralVariantPatterns.R, in query order, then the
# triple inversions selected above.
allPatterns <- c(list(c(1L, -2L, 3L),            # X a Y
                      c(1L, -2L, -3L, 4L),       # X a b Y
                      c(1L, -3L, -4L, 2L, 5L),   # X b c A Y
                      c(1L, 4L, -2L, -3L, 5L)),  # X C a b Y
                 selected)
patternInversions <- lapply(allPatterns, inversionsOfWindow)

# Checks: as many inversions as the distance; every junction of each genome
# is in one inversion at least, and in one only when no two inversions share
# a breakpoint.
for (k in seq_along(allPatterns)) {
  p <- allPatterns[[k]]
  windowJunctions <- seq_len(length(p) - 1)
  d <- if (length(p) <= 5) getDistance(distanceBall(length(p), 3, fixedFlanks = TRUE), p) else 3L
  stopifnot(length(patternInversions[[k]]) == d)
  for (genome in c("t", "q")) {
    used <- unlist(lapply(patternInversions[[k]], `[[`, genome))
    stopifnot(setequal(used, windowJunctions))
    shared <- 2 * d > length(windowJunctions)
    stopifnot(shared || !anyDuplicated(used))
  }
}
# Check: swapping the genomes swaps the junctions of the two genomes
keyOf <- function(inversions, swapped = FALSE)
  paste(sort(vapply(inversions, \(x) if (swapped) paste(paste(x$q, collapse = ","), paste(x$t, collapse = ","))
                                     else         paste(paste(x$t, collapse = ","), paste(x$q, collapse = ",")), "")),
        collapse = " | ")
allKeys <- vapply(allPatterns, key, "")
for (k in seq_along(allPatterns)) {
  swappedPattern <- match(key(inversePermutation(allPatterns[[k]])), allKeys)
  stopifnot(identical(keyOf(patternInversions[[swappedPattern]]), keyOf(patternInversions[[k]], swapped = TRUE)))
}

names(patternInversions) <- vapply(allPatterns, windowName, "")

# Internal data of the package ------------------------------------------
#
# R/sysdata.rda holds all the internal data of the package, which are these
# two objects only: add any other one to this call.
save(tripleInversionPatterns, patternInversions, file = "R/sysdata.rda", compress = "xz")

