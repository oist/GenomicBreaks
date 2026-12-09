# Generic matcher for patterns of structural variants (internal functions).
#
# An _arrangement_ describes a window of `w` consecutive ranges in _target_
# order, from a left flank `X` to a right flank `Y`, as a permutation vector
# `v` (see permutationVector()): `v[i]` is the rank, on the _query_ genome, of
# the i-th range of the window, negative when that range is on the minus
# strand.  Arrangements are written with the flanks on the plus strand; the
# same arrangement read on the other strand of the _query_ genome is given by
# otherStrandArrangement().
#
# The matcher generalises the look-ahead coding pattern, first written for
# flagDoubleInversions(), to windows of any length: for each range `i`, it
# collects the `qnext` and `strand` values of the ranges `i` to `i + w - 1`,
# and compares them with the values implied by the arrangement, which are
# `precede(IPos(abs(v))) - seq_along(v)` and the signs of `v`.  The `qnext`
# value of the last range in _query_ order is `NA` and is not tested.  All the
# ranges of a window must be on one _target_ sequence; the _query_ adjacencies
# already imply one _query_ sequence.  Ranges on the `*` strand never match,
# as arrangements only have plus and minus strands.

# The same arrangement, read on the other strand of the query genome.

otherStrandArrangement <- function(v) -sign(v) * (length(v) + 1 - abs(v))

# Name of an arrangement, in the notation of the help pages: the ranges of the
# window in _query_ order, `X` and `Y` being the flanks and `A`, `B`, `C`...
# the central ranges in _target_ order, in lower case on the minus strand.
# For instance arrangementName(c(1, 4, -2, -3, 5)) is "X b c A Y".

arrangementName <- function(v) {
  w <- length(v)
  rangeNames <- c("X", LETTERS[seq_len(w - 2)], "Y")
  o <- order(abs(v))
  paste(ifelse(v[o] > 0, rangeNames[o], tolower(rangeNames[o])), collapse = " ")
}

# Look-ahead values for windows of `w` ranges: a DataFrame with one row per
# range `i`, whose List columns hold the values of the ranges `i` to
# `i + w - 1` (NA past the end of the object):
#  - qnext:  offset of the range that it immediately precedes on the query
#            (IntegerList);
#  - qgap:   number of bases between it and that range on the query
#            (IntegerList);
#  - tgap:   number of bases between it and the next range on the target, NA
#            for the last range of a sequence (IntegerList);
#  - strand: its strand (FactorList).
# The logical column sameSeq is TRUE when ranges `i` and `i + w - 1` are on
# the same target sequence; as the object is sorted, all ranges between them
# are too.  The strand of the query ranges is ignored: the orientation of an
# alignment is the strand of its target range.

arrangementLookAhead <- function(gb, w) {
  n <- length(gb)
  # The w values starting at each range, padded with NA past the end
  windows <- function(x) extractList(x[c(seq_len(n), rep(NA, w - 1))],
                                     IRanges(seq_len(n), width = w))
  qnext0 <- precedeZW(gb$query, ignore.strand = TRUE) - seq_along(gb)
  nxt    <- seq_along(gb) + qnext0
  qgap0  <- rep(NA_integer_, n)
  hasNext <- !is.na(nxt)
  qgap0[hasNext] <- distance(gb$query[hasNext], gb$query[nxt[hasNext]], ignore.strand = TRUE)
  tgap0  <- dist2next(granges(gb), ignore.strand = TRUE)$dist
  tgap0[is.infinite(tgap0)] <- NA  # Last range of a sequence
  tseq0  <- decode(seqnames(gb))
  lastInWindow <- seq_len(n) + w - 1
  lastInWindow[lastInWindow > n] <- NA
  DataFrame(qnext   = windows(qnext0),
            qgap    = windows(qgap0),
            tgap    = windows(as.integer(tgap0)),
            strand  = windows(decode(strand(gb))),
            sameSeq = tseq0 == tseq0[lastInWindow])
}

# For each arrangement of a list, a logical vector: does the window that
# starts at each range match the arrangement?  Ranges more than `tol` bases
# apart on either genome are not considered adjacent.  The List columns are
# unlisted once, and the values of all windows are compared at once.  As all
# windows have `w` values, the result of each window is then summarised as a
# column of a matrix with `w` rows: this gives the same result as
# all(relist(ok, la$qnext)) without its cost per call (2 ms, too much for the
# many small objects of simulations).

matchArrangements <- function(la, arrangements, tol = Inf) {
  n <- nrow(la)
  values <- lapply(as.list(la), unlist, use.names = FALSE)
  each   <- function(x) rep(x, n)
  lapply(arrangements, \(v) {
    w <- length(v)
    stopifnot(length(values$qnext) == w * n)
    expected <- precede(IPos(abs(v))) - seq_along(v)
    strands  <- factor(ifelse(v > 0, "+", "-"), levels = levels(values$strand))
    ok <- values$strand == each(strands) &
      # The last range in query order has no next range to check
      (each(is.na(expected)) |
         (values$qnext == each(expected) & values$qgap <= tol)) &
      # The last range in target order has no gap to check
      (each(seq_len(w) == w) | values$tgap <= tol)
    values$sameSeq %in% TRUE & colSums(matrix(ok %in% TRUE, nrow = w)) == w
  })
}

# For each range, the name of the arrangement of a list (in either reading)
# that matches the window starting at this range, or NA.  When several
# arrangements match, the first one in the list is reported.

flagArrangements <- function(gb, arrangements, tol = Inf) {
  matched <- rep(NA_character_, length(gb))
  for (w in sort(unique(lengths(arrangements)))) {
    if (length(gb) < w) next
    readings <- unlist(lapply(arrangements[lengths(arrangements) == w],
                              \(v) list(v, otherStrandArrangement(v))),
                       recursive = FALSE)
    found <- matchArrangements(arrangementLookAhead(gb, w), readings, tol)
    for (k in seq_along(readings)) {
      new <- is.na(matched) & found[[k]]
      matched[new] <- arrangementName(readings[[k]])
    }
  }
  matched
}
