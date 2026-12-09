# Simulations stored in the package (see ?simulateRearrangements), rebuilt as
# GBreaks objects.
loadSimulations <- function(n = Inf) {
  f <- system.file("extdata/simulatedRearrangements.rds", package = "GenomicBreaks")
  # Fallback when the tests are run on sourced files, without the package
  if (f == "") f <- test_path("../../inst/extdata/simulatedRearrangements.rds")
  sims <- readRDS(f)
  sims <- head(sims, n)
  lapply(sims, \(s) permutationVectorToGBreaks(s$v, s$tsplit, s$qsplit))
}

# Brute-force implementation of the definition of flagTranslocations(), for
# a sorted object.  Returns the expected `tra` and `trs` flags.
#  - tra: U A V consecutive on one target sequence, U and V on the same
#    strand, and V immediately after U on the query, in the direction of the
#    strand.
#  - trs: X Y consecutive on one target sequence and on the same strand, with
#    exactly one range between them on the query, in the direction of the
#    strand.
#  Unstranded ranges are tested in both directions.
bruteTranslocations <- function(gb) {
  n  <- length(gb)
  ts <- as.character(seqnames(gb))
  qs <- as.character(seqnames(gb$query))
  st <- as.character(strand(gb))
  qrank <- ave(start(gb$query), qs, FUN = rank)
  steps <- lapply(st, \(s) switch(s, "+" = 1, "-" = -1, "*" = c(-1, 1)))
  tra <- trs <- logical(n)
  for (i in seq_len(n)) {
    if (i + 2 <= n) {
      U <- i; V <- i + 2
      if (ts[U] == ts[V] && st[U] == st[V] && qs[U] == qs[V] &&
          any(qrank[V] == qrank[U] + steps[[U]])) tra[U] <- TRUE
    }
    if (i + 1 <= n) {
      X <- i; Y <- i + 1
      if (ts[X] == ts[Y] && st[X] == st[Y] && qs[X] == qs[Y] &&
          any(qrank[Y] == qrank[X] + 2 * steps[[X]])) trs[X] <- TRUE
    }
  }
  list(tra = tra, trs = trs)
}

# Brute-force implementation of the definition of flagArrangements(), for a
# sorted object whose query ranges do not overlap.  The window of w ranges
# starting at range i matches the permutation vector v (see
# permutationVector()) when its ranges are consecutive on one target
# sequence, have the strands of v, and are consecutive on one query sequence
# in the order of abs(v), with no other range between them, all gaps being at
# most tol on both genomes.  Each arrangement is also read on the other strand
# of the query.  Returns the name of the first matching arrangement on the
# first range of the window, or NA.
bruteArrangements <- function(gb, arrangements, tol = Inf) {
  n  <- length(gb)
  ts <- as.character(seqnames(gb))
  st <- as.character(strand(gb))
  q  <- gb$query
  qs <- as.character(seqnames(q))
  qrank <- integer(n)
  qrank[order(qs, start(q), end(q))] <- seq_len(n)
  readings <- unlist(lapply(arrangements, \(v) list(v, otherStrandArrangement(v))),
                     recursive = FALSE)
  keys <- vapply(readings, paste, "", collapse = " ")
  out  <- rep(NA_character_, n)
  for (w in sort(unique(lengths(readings)))) for (i in seq_len(max(0, n - w + 1))) {
    if (!is.na(out[i])) next   # Shorter windows first
    idx <- i + seq_len(w) - 1
    if (any(ts[idx] != ts[i]) || any(qs[idx] != qs[i]) || any(st[idx] == "*")) next
    # No other range between them on the query
    if (max(qrank[idx]) - min(qrank[idx]) != w - 1) next
    # The permutation vector of the window: query ranks, signed by strand
    k <- match(paste(rank(qrank[idx]) * ifelse(st[idx] == "+", 1, -1), collapse = " "), keys)
    if (is.na(k)) next
    byQuery <- idx[order(qrank[idx])]
    if (isTRUE(all(distance(granges(gb)[idx[-w]], granges(gb)[idx[-1]], ignore.strand = TRUE) <= tol)) &&
        isTRUE(all(distance(q[byQuery[-w]], q[byQuery[-1]], ignore.strand = TRUE) <= tol)))
      out[i] <- arrangementName(readings[[k]])
  }
  out
}

# One object in which the arrangements follow each other along both genomes:
# the k-th arrangement uses the blocks following those of the previous ones,
# so that windows also cross from one arrangement to the next.
concatenateArrangements <- function(arrangements) {
  offsets <- cumsum(c(0, head(lengths(arrangements), -1)))
  permutationVectorToGBreaks(unlist(mapply(\(v, o) sign(v) * (abs(v) + o),
                                           arrangements, offsets, SIMPLIFY = FALSE)))
}

# Combine objects into one, each on target and query sequences of its own, so
# that a function can be run once on all of them.
combineObjects <- function(objects) {
  pieces <- lapply(seq_along(objects), \(k) {
    gb <- objects[[k]]
    GBreaks(target = GRanges(paste0("o", k, "_", seqnames(gb)), ranges(gb), strand = strand(gb)),
            query  = GRanges(paste0("o", k, "_", seqnames(gb$query)), ranges(gb$query),
                             strand = strand(gb$query)))
  })
  # The pieces share no sequence, which is the point: do not warn about it.
  suppressWarnings(do.call(c, pieces))
}

# Give random strands to the query ranges, which the flag functions ignore:
# the orientation of an alignment is the strand of its target range.
randomQueryStrands <- function(gb) {
  q <- gb$query
  strand(q) <- sample(c("+", "-"), length(q), replace = TRUE)
  gb$query <- q
  gb
}

# All signed permutation vectors of length n.
allSignedArrangements <- function(n) {
  p <- as.matrix(expand.grid(rep(list(seq_len(n)), n)))
  p <- p[apply(p, 1, \(r) length(unique(r)) == n), , drop = FALSE]
  s <- as.matrix(expand.grid(rep(list(c(-1, 1)), n)))
  unlist(lapply(seq_len(nrow(p)), \(i) lapply(seq_len(nrow(s)), \(j) unname(p[i, ] * s[j, ]))),
         recursive = FALSE)
}

# Shorten each range by 0 to `max` bases on each genome, so that the gaps
# between blocks built by permutationVectorToGBreaks() vary.
jitterGaps <- function(gb, max = 20) {
  n <- length(gb)
  ranges(gb) <- IRanges(start(gb), width = width(gb) - sample(0:max, n, TRUE))
  gb$query   <- GRanges(seqnames(gb$query),
                        IRanges(start(gb$query), width = width(gb$query) - sample(0:max, n, TRUE)),
                        seqinfo = seqinfo(gb$query))
  gb
}

# Move the first or the last range of a GBreaks object to a new target
# sequence, ordered before or after the existing ones so that the object stays
# sorted.  The query ranges are unchanged.
moveToOtherTargetSeq <- function(gb, i) {
  stopifnot(i %in% c(1, length(gb)))
  if (i == 1) {
    seqlevels(gb) <- c("chr0", seqlevels(gb))
    seqnames(gb)[i] <- "chr0"
  } else {
    seqlevels(gb) <- c(seqlevels(gb), "chrZ")
    seqnames(gb)[i] <- "chrZ"
  }
  gb
}

# Remove the orientation of all ranges, as in objects made from unoriented
# reciprocal best hits.
unstrand <- function(gb) {
  strand(gb) <- "*"
  gb
}

# Add the bridge regions (unstranded "mapped regions" between colinear
# alignments) to a GBreaks object.
withBridges <- function(gb) {
  br <- bridgeRegions(gb)
  out <- c(granges(gb), granges(br))
  out$query <- c(gb$query, br$query)
  sort(GBreaks(out), ignore.strand = TRUE)
}

# Make the blocks of an object built by permutationVectorToGBreaks() (with the
# default spacing of 100) adjacent on both genomes, so that its bridge regions
# have a width of zero.
adjacent <- function(gb) {
  ranges(gb) <- IRanges(start(gb), width = 100)
  gb$query   <- GRanges(seqnames(gb$query), IRanges(start(gb$query), width = 100),
                        seqinfo = seqinfo(gb$query))
  gb
}

# Same as withBridges(), but the bridge regions carry the strand of their
# flanks, as in wholeGenomeClassification().
withStrandedBridges <- function(gb) {
  x  <- withBridges(gb)
  st <- as.character(strand(x))
  for (i in which(st == "*")) st[i] <- st[i - 1]
  strand(x) <- st
  x
}
