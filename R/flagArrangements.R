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
# The matcher generalises the look-ahead coding pattern of
# flagDoubleInversions() to windows of any length: for each range `i`, it
# collects the `qnextK` and `strandK` values of the ranges `i` to `i + w - 1`,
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

# Look-ahead values for windows of `w` ranges: matrices with one row per
# range `i` and one column per offset `K` from 0 to `w - 1`, holding the
# values of range `i + K`:
#  - qnext: offset of the range that it immediately precedes on the query;
#  - qgap:  number of bases between it and that range on the query;
#  - tgap:  number of bases between it and the next range on the target;
#  - strand: its strand.
# sameSeq is TRUE when ranges `i` and `i + w - 1` are on the same target
# sequence; as the object is sorted, all ranges between them are too.
# The strand of the query ranges is ignored: the orientation of an alignment
# is the strand of its target range.

arrangementLookAhead <- function(gb, w) {
  n <- length(gb)
  shift <- function(x, K) if (K == 0) x else c(tail(x, -K), rep(NA, min(K, n)))
  lookAhead <- function(x) do.call(cbind, lapply(seq_len(w) - 1, \(K) shift(x, K)))
  qnext0 <- precedeZW(gb$query, ignore.strand = TRUE) - seq_along(gb)
  nxt    <- seq_along(gb) + qnext0
  qgap0  <- rep(NA_real_, n)
  hasNext <- !is.na(nxt)
  qgap0[hasNext] <- distance(gb$query[hasNext], gb$query[nxt[hasNext]], ignore.strand = TRUE)
  tgap0  <- dist2next(granges(gb), ignore.strand = TRUE)$dist
  tseq0  <- as.character(seqnames(gb))
  list(w       = w,
       qnext   = lookAhead(qnext0),
       qgap    = lookAhead(qgap0),
       tgap    = lookAhead(tgap0),
       strand  = lookAhead(as.character(decode(strand(gb)))),
       sameSeq = tseq0 == shift(tseq0, w - 1))
}

# Logical vector: does the window that starts at each range match the
# arrangement `v` ?  Ranges more than `tol` bases apart on either genome are
# not considered adjacent.

matchArrangement <- function(la, v, tol = Inf) {
  stopifnot(length(v) == la$w)
  expected <- precede(IPos(abs(v))) - seq_along(v)
  strands  <- ifelse(v > 0, "+", "-")
  match <- la$sameSeq
  for (K in seq_along(v)) {
    match <- match & la$strand[, K] == strands[K]
    if (!is.na(expected[K]))
      match <- match & la$qnext[, K] == expected[K] & la$qgap[, K] <= tol
    if (K < length(v))
      match <- match & la$tgap[, K] <= tol
  }
  vapply(match, isTRUE, logical(1))  # Turn NAs into FALSE
}

# For each range, the name of the arrangement of a list (in either reading)
# that matches the window starting at this range, or NA.  When several
# arrangements match, the first one in the list is reported.

flagArrangements <- function(gb, arrangements, tol = Inf) {
  matched <- rep(NA_character_, length(gb))
  for (w in sort(unique(lengths(arrangements)))) {
    if (length(gb) < w) next
    la <- arrangementLookAhead(gb, w)
    for (v in arrangements[lengths(arrangements) == w]) {
      for (reading in list(v, otherStrandArrangement(v))) {
        found <- is.na(matched) & matchArrangement(la, reading, tol)
        matched[found] <- arrangementName(reading)
      }
    }
  }
  matched
}
