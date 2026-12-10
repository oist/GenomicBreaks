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

# Brute-force implementation of the definition of windowArrangements(), for a
# sorted object whose query ranges do not overlap.  The window of w ranges
# starting at range i has a name when its ranges are consecutive on one target
# sequence, are on the plus or minus strand, and are consecutive on one query
# sequence, with no other range between them, all gaps being at most tol on
# both genomes.  Its name is that of its permutation vector (see
# permutationVector()): the query ranks of its ranges, signed by strand.  This
# uses the order of the query ranges, not precede() or the look-ahead values.
# With ignore.strand = TRUE, all ranges are read as if on the plus strand.
bruteWindowNames <- function(gb, w, tol = Inf, ignore.strand = FALSE) {
  n   <- length(gb)
  out <- rep(NA_character_, n)
  if (n < w) return(out)
  ts <- as.character(seqnames(gb))
  st <- if (ignore.strand) rep("+", n) else as.character(strand(gb))
  q  <- gb$query
  qs <- as.character(seqnames(q))
  byQuery <- order(qs, start(q), end(q))
  qrank <- integer(n)
  qrank[byQuery] <- seq_len(n)
  # Gaps to the next range on the target, and to the range of next rank on
  # the query (NA between sequences)
  tgap <- c(distance(granges(gb)[-n], granges(gb)[-1], ignore.strand = TRUE), NA)
  qgapAfterRank <- c(distance(q[byQuery[-n]], q[byQuery[-1]], ignore.strand = TRUE), NA)
  for (i in seq_len(n - w + 1)) {
    idx <- i + seq_len(w) - 1
    r   <- qrank[idx]
    if (any(ts[idx] != ts[i]) || any(qs[idx] != qs[i]) || any(st[idx] == "*")) next
    # No other range between them on the query
    if (max(r) - min(r) != w - 1) next
    if (!isTRUE(all(tgap[idx[-w]] <= tol)) ||
        !isTRUE(all(qgapAfterRank[min(r) + seq_len(w - 1) - 1] <= tol))) next
    out[i] <- arrangementName((r - min(r) + 1) * ifelse(st[idx] == "+", 1, -1))
  }
  out
}

# Brute-force implementation of the definition of flagArrangements(), from
# window names computed by bruteWindowNames(): `names` is a list with one
# vector of names per window width, in increasing order.  Returns the name of
# the window that starts at each range when it is one of the arrangements, in
# either reading (see otherStrandArrangement()), or NA.  Shorter windows first.
bruteArrangements <- function(names, arrangements) {
  readings <- c(arrangements, lapply(arrangements, otherStrandArrangement))
  known <- vapply(readings, arrangementName, "")
  out   <- rep(NA_character_, length(names[[1]]))
  for (name in names) {
    found <- is.na(out) & name %in% known
    out[found] <- name[found]
  }
  out
}

# Brute-force implementation of the definition of coalesce_contigs(), for an
# object where all ranges are stranded, or all are on the `*` strand.  Two
# consecutive ranges are colinear when their window reads "X Y" or "y x" (see
# bruteWindowNames()), or, when all ranges are on the `*` strand, "X Y" or
# "Y X".  Each run of colinear ranges becomes one range on each genome, from
# the smallest start to the largest end of its ranges.
bruteCoalesce <- function(gb, tol = Inf) {
  gb <- sort(gb, ignore.strand = TRUE)
  unstranded <- all(as.character(strand(gb)) == "*")
  pairs <- bruteWindowNames(gb, 2, tol, ignore.strand = unstranded)
  colinear <- pairs %in% (if (unstranded) c("X Y", "Y X") else c("X Y", "y x"))
  run   <- cumsum(c(TRUE, !head(colinear, -1)))
  first <- !duplicated(run)
  q <- gb$query
  target <- GRanges(seqnames(gb)[first],
                    IRanges(as.vector(tapply(start(gb), run, min)), as.vector(tapply(end(gb), run, max))),
                    strand = strand(gb)[first], seqinfo = seqinfo(gb))
  query  <- GRanges(seqnames(q)[first],
                    IRanges(as.vector(tapply(start(q), run, min)), as.vector(tapply(end(q), run, max))),
                    seqinfo = seqinfo(q))
  out <- GBreaks(target = target, query = query)
  score(out) <- width(out)
  sort(out, ignore.strand = TRUE)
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

# Brute-force definitions for findSVs().  The bases between two ranges on one
# sequence, whatever their order: a range of width zero when they are
# adjacent.  The ranges must not overlap.  The ranges are given as rows of a
# data frame (see asTable()), or as two GRanges objects of length one.
asTable <- function(r) data.frame(seq = as.character(seqnames(r)), start = start(r), end = end(r))
bruteGapRows <- function(df, i, j) {
  stopifnot(df$seq[i] == df$seq[j])
  if (df$start[j] < df$start[i]) { tmp <- i; i <- j; j <- tmp }
  stopifnot(df$end[i] < df$start[j])
  paste0(df$seq[i], ":", df$end[i] + 1, "-", df$start[j] - 1)
}
bruteGap <- function(a, b) bruteGapRows(rbind(asTable(a), asTable(b)), 1, 2)

# The gaps between the consecutive ranges of `r` listed in `idx`.
bruteJunctions <- function(r, idx) {
  df <- asTable(r)
  vapply(seq_len(length(idx) - 1), \(k) bruteGapRows(df, idx[k], idx[k + 1]), "")
}

# The event of the window of `w` ranges of `gb` that starts at range `i`: the
# span of its central ranges on each genome, the gaps between consecutive
# ranges in target order and in query order, and the region from just after
# X to just before Y on each genome.
bruteWindowEvent <- function(gb, i, w) {
  idx     <- i:(i + w - 1)
  central <- idx[-c(1, w)]
  t       <- asTable(gb)
  q       <- asTable(gb$query)
  byQuery <- idx[order(q$start[idx])]
  span    <- function(df) paste0(df$seq[central[1]], ":", min(df$start[central]),
                                 "-", max(df$end[central]))
  gaps    <- function(df, idx) vapply(seq_len(length(idx) - 1),
                                      \(k) bruteGapRows(df, idx[k], idx[k + 1]), "")
  list(target  = span(t), query = span(q),
       tbreaks = gaps(t, idx), qbreaks = gaps(q, byQuery),
       tregion = bruteGapRows(t, idx[1], idx[w]),
       qregion = bruteGapRows(q, byQuery[1], byQuery[w]))
}
