# Generates R/tripleInversionPatterns.R, the patterns of triple inversions
# matched by findSVs(), and R/patternInversions.R, the simple inversions that
# make each pattern (see the end of this file).  Run from the root of the
# repository with
#
#   Rscript data-raw/StructuralVariantPatterns.R
#
# Windows of k central ranges between two flanks X and Y that did not move
# relative to each other are framed signed permutations: X is 1, the central
# ranges are 2 to k + 1 in target order, and Y is k + 2.  A window is written
# in query order (lower case or negative: minus strand).  Distances are
# computed by breadth-first search from the colinear state and from its full
# reversal (the same genome read on the other strand), with two move sets:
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
#      minimal scenario: at least 2 of the 3 pairs of inversions cross
#      (neither disjoint nor nested), compared by the positions they act on.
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

# Distances from the colinear state, up to `radius`, in an environment keyed
# by key().  With fixedFlanks = TRUE, the flanks can not move and only the
# identity is colinear: this is the standard setting of the Hannenhalli and
# Pevzner theory, used here to check the results.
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

breakpoints <- function(p) sum(diff(p) != 1)

decomposable <- function(p) {
  k <- length(p) - 2
  central <- abs(p[-c(1, length(p))])
  for (m in seq_len(k - 1)) {
    if (identical(sort(central[seq_len(m)]), seq_len(m) + 1L)) return(TRUE)
    if (identical(sort(central[-seq_len(m)]), seq_len(k - m) + m + 1L)) return(TRUE)
  }
  FALSE
}

crossing <- function(a, b) {
  disjoint <- a[2] < b[1] || b[2] < a[1]
  nested   <- (a[1] <= b[1] && b[2] <= a[2]) || (b[1] <= a[1] && a[2] <= b[2])
  !(disjoint || nested)
}

# Smallest number of crossing pairs among the minimal inversion scenarios
minCrossing <- function(p, dist) {
  n <- length(p)
  explore <- function(p, chosen) {
    d <- getDistance(dist, p)
    if (d == 0) {
      pairs <- utils::combn(length(chosen), 2, simplify = FALSE)
      return(sum(vapply(pairs, \(ij) crossing(chosen[[ij[1]]], chosen[[ij[2]]]), logical(1))))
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
  v[abs(p)] <- sign(p) * seq_along(p)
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

# Check: number of framed signed permutations of n elements at reversal
# distance 1, 2 and 3, against the closed formulas presented by Ernst et al.
# (2023, "Enumerating signed permutations by reversal distance").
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
  windows <- Filter(\(p) breakpoints(p) == k + 1, allWindows(k))
  dinv <- vapply(windows, \(p) getDistance(inv, p), integer(1))
  # Check: same distances as in the standard setting
  stopifnot(identical(dinv, vapply(windows, \(p) getDistance(std, p), integer(1))))
  triple <- windows[!is.na(dinv) & dinv == 3]
  keep <- Filter(\(p) is.na(getDistance(tra, p)) && !decomposable(p) && minCrossing(p, inv) >= 2,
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

entries <- vapply(selected, \(p) {
  v <- toPermutationVector(p)
  sprintf('  "%s" = c(%s)', windowName(p), paste0(v, "L", collapse = ", "))
}, "")
k <- lengths(selected) - 2
out <- c(
  "# Generated by data-raw/StructuralVariantPatterns.R: do not edit by hand.",
  "#",
  "# Patterns of triple overlapping inversions (see structuralVariantPatterns()),",
  "# as permutation vectors read with the flanks on the plus strand (see",
  "# R/windowPatterns.R), named in query order.",
  "",
  "tripleInversionPatterns <- list(",
  "  # 4 central ranges: 5 breakpoints, reuse rate 1.2",
  paste0(entries[k == 4], ","),
  "  # 5 central ranges: 6 breakpoints, reuse rate 1 (no reuse)",
  paste0(entries[k == 5], c(rep(",", sum(k == 5) - 1), "")),
  ")")
writeLines(out, "R/tripleInversionPatterns.R")

# The simple inversions of each pattern ---------------------------------

# findSVs() reports one inversion per row, with its breakpoint regions.  Each
# pattern is therefore resolved into the inversions of its minimal scenarios,
# and each inversion is described by the junctions of the window where its
# breakpoints are: junction i is between the i-th and the (i + 1)-th range of
# the window, in target order (`t`) or in query order, read in the direction
# of the flanks (`q`).
#
# A range has two extremities: its tail and its head, in target orientation.
# A junction is an adjacency of two extremities.  An inversion cuts two
# adjacencies and makes two others.
#  - An adjacency that it cuts is a junction of the target genome, or an
#    adjacency made by an earlier inversion of the scenario (a reused
#    breakpoint).  The gap of such an adjacency is made of a part of each of
#    the two target junctions of its extremities, so the breakpoint is in one
#    of these two junctions.
#  - An adjacency that it makes is a junction of the query genome, or is cut
#    by a later inversion; it is then in one of the two query junctions of
#    its extremities.
# When a pattern has several minimal scenarios, the junctions kept for each
# inversion are those that are compatible with all of them.
#
# Result: in the patterns without breakpoint reuse (X a Y, the two double
# inversions and the 18 triple inversions of 5 central ranges), each
# inversion has two junctions on each genome, and each junction belongs to
# one inversion: these are the cycles of the breakpoint graph, which all have
# two junctions per genome.  In X a b Y (two scenarios), the two inversions
# share the middle junction on each genome.  In the 8 triple inversions of 4
# central ranges (one scenario each), one inversion has two junctions on each
# genome, one has two on the target genome and three on the query genome, and
# one has three and two: the reused breakpoint is in one of two junctions.

leftExtremity  <- function(x) paste0(abs(x), if (x > 0) "t" else "h")
rightExtremity <- function(x) paste0(abs(x), if (x > 0) "h" else "t")
adjacency      <- function(a, b) paste(sort(c(rightExtremity(a), leftExtremity(b))), collapse = "-")
adjacencies    <- function(p) vapply(seq_len(length(p) - 1), \(i) adjacency(p[i], p[i + 1]), "")

# All the minimal scenarios of inversions of central segments that turn the
# target arrangement into the window p (in query order): for each inversion,
# the adjacencies that it cuts and those that it makes.
minimalScenarios <- function(p) {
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
        step <- list(cut  = c(adjacency(s[i - 1], s[i]), adjacency(s[j], s[j + 1])),
                     made = c(adjacency(m[i - 1], m[i]), adjacency(m[j], m[j + 1])))
        explore(m, left - 1, c(steps, list(step)))
      }
    }
    explore(seq_len(n), d, list())
    if (length(found) > 0) return(found)
  }
  stop("No scenario of 3 inversions or fewer.")
}

# The junctions where the breakpoints of each inversion of a scenario can be
scenarioInversions <- function(steps, p) {
  target <- adjacencies(seq_along(p))
  query  <- adjacencies(p)
  junctionsOf <- function(a, junctions) {
    if (a %in% junctions) return(match(a, junctions))
    extremities <- strsplit(a, "-")[[1]]
    which(vapply(strsplit(junctions, "-"), \(j) any(extremities %in% j), logical(1)))
  }
  lapply(steps, \(step) list(t = sort(unique(unlist(lapply(step$cut,  junctionsOf, target)))),
                             q = sort(unique(unlist(lapply(step$made, junctionsOf, query))))))
}

# The inversions of a window: the junctions compatible with every minimal
# scenario.  The inversions of two scenarios are paired so that each pair
# shares two junctions or more on each genome.
inversionsOfWindow <- function(p) {
  scenarios <- lapply(minimalScenarios(p), scenarioInversions, p)
  inversions <- scenarios[[1]]
  for (other in scenarios[-1]) {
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
# is in one inversion at least, and in one only when no breakpoint is reused.
for (k in seq_along(allPatterns)) {
  p <- allPatterns[[k]]
  junctions <- seq_len(length(p) - 1)
  d <- if (length(p) <= 5) getDistance(distanceBall(length(p), 3, fixedFlanks = TRUE), p) else 3L
  stopifnot(length(patternInversions[[k]]) == d)
  for (genome in c("t", "q")) {
    used <- unlist(lapply(patternInversions[[k]], `[[`, genome))
    stopifnot(setequal(used, junctions))
    reuse <- 2 * d > length(junctions)
    stopifnot(reuse || !anyDuplicated(used))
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

vectorText <- function(x) sprintf("c(%s)", paste0(x, "L", collapse = ", "))
entries <- mapply(\(p, inversions) {
  parts <- vapply(inversions, \(x) sprintf("list(t = %s, q = %s)", vectorText(x$t), vectorText(x$q)), "")
  sprintf('  "%s" = list(%s)', windowName(p), paste(parts, collapse = ",\n      "))
}, allPatterns, patternInversions)
out <- c(
  "# Generated by data-raw/StructuralVariantPatterns.R: do not edit by hand.",
  "#",
  "# The simple inversions that make each pattern of structuralVariantPatterns().",
  "# Each inversion is described by the junctions of the window where its",
  "# breakpoints are: junction i is between the i-th and the (i + 1)-th range of",
  "# the window, in target order (`t`), or in query order read in the direction",
  "# of the flanks (`q`).  An inversion has three junctions on a genome when one",
  "# of its breakpoints reuses a junction made by another inversion of the",
  "# pattern: the reused breakpoint is in one of the two junctions that it",
  "# shares with that inversion.",
  "",
  "patternInversions <- list(",
  paste0(entries, c(rep(",", length(entries) - 1), "")),
  ")")
writeLines(out, "R/patternInversions.R")

