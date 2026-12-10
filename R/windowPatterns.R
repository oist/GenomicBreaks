# Pattern matching for findSVs(), coalesce_contigs() and bridgeRegions()
# (internal functions).
#
# A _pattern_ describes a window of `w` consecutive ranges in _target_
# order, from a left flank `X` to a right flank `Y`, as a permutation vector
# `v` (see permutationVector()): `v[i]` is the rank, on the _query_ genome, of
# the i-th range of the window, negative when that range is on the minus
# strand.  Patterns are written with the flanks on the plus strand; the
# same pattern read on the other strand of the _query_ genome is given by
# otherStrandReading().  Each pattern has a name, such as
# "X b c A Y" (see patternName()).
#
# The matcher names the pattern of every window; findSVs() then looks the
# names up in the table of patterns (see structuralVariantPatterns()).  It
# generalises the look-ahead coding pattern, first written for the double
# inversions of earlier versions: `qnext` is the offset of the range
# that a range immediately precedes on the _query_ genome, so it does not
# depend on where the window is in the object.  A window has a name when its
# ranges form one block on the _query_ genome: in _query_ order, each range is
# immediately followed by the next one, according to `qnext`.
# All the ranges of a window must be on one _target_ sequence (the chain
# already implies one _query_ sequence), and on the plus or minus strand.
# One look-ahead table serves all window widths, so that all the tables of
# structural variants can be matched in one pass.
#
# The code uses DataFrame and List structures, which are easier to audit.
# Faster versions that use matrices or numeric codes are recorded in
# AGENTS.md, in case speed becomes a concern.

#' @importFrom S4Vectors DataFrame decode unstrsplit
NULL

# The same pattern, read on the other strand of the query genome.

otherStrandReading <- function(v) -sign(v) * (length(v) + 1 - abs(v))

# Name of a pattern, in the notation of the help pages: the ranges of the
# window in _query_ order, `X` and `Y` being the flanks and `A`, `B`, `C`...
# the central ranges in _target_ order, in lower case on the minus strand.
# For instance patternName(c(1, 4, -2, -3, 5)) is "X b c A Y".

patternName <- function(v) {
  w <- length(v)
  rangeNames <- c("X", LETTERS[seq_len(w - 2)], "Y")
  o <- order(abs(v))
  paste(ifelse(v[o] > 0, rangeNames[o], tolower(rangeNames[o])), collapse = " ")
}

# Look-ahead values for windows of up to `w` ranges: a DataFrame with one row
# per range `i`, whose List columns hold the values of the ranges `i` to
# `i + w - 1` (NA past the end of the object):
#  - qnext:  offset of the range that it immediately precedes on the query
#            (IntegerList);
#  - qgap:   number of bases between it and that range on the query
#            (IntegerList);
#  - qrank:  its rank on the query, ranges being ordered by sequence and
#            position as precedeZW() sees them (zero-width ranges as points),
#            so that a range always ranks before the range that it precedes
#            (IntegerList);
#  - tgap:   number of bases between it and the next range on the target, NA
#            for the last range of a sequence (IntegerList);
#  - strand: its strand (FactorList);
#  - tseq:   its target sequence (FactorList).
# The values of a window of fewer ranges are the first values of each row
# (heads()).  The strand of the query ranges is ignored: the orientation of an
# alignment is the strand of its target range.

windowLookAhead <- function(gb, w) {
  n <- length(gb)
  # The w values starting at each range, padded with NA past the end
  windows <- function(x) extractList(x[c(seq_len(n), rep(NA, w - 1))],
                                     IRanges(seq_len(n), width = w))
  qnext0 <- precedeZW(gb$query, ignore.strand = TRUE) - seq_along(gb)
  nxt    <- seq_along(gb) + qnext0
  qgap0  <- rep(NA_integer_, n)
  hasNext <- !is.na(nxt)
  qgap0[hasNext] <- distance(gb$query[hasNext], gb$query[nxt[hasNext]], ignore.strand = TRUE)
  qrank0 <- rank(unstrand(zeroWidthAsPoints(gb$query)), ties.method = "first")
  tgap0  <- dist2next(granges(gb), ignore.strand = TRUE)$dist
  tgap0[is.infinite(tgap0)] <- NA  # Last range of a sequence
  DataFrame(qnext  = windows(qnext0),
            qgap   = windows(qgap0),
            qrank  = windows(as.integer(qrank0)),
            tgap   = windows(as.integer(tgap0)),
            strand = windows(decode(strand(gb))),
            tseq   = windows(decode(seqnames(gb))))
}

# For each row of a look-ahead table of at least `w` ranges: is the window of
# `w` ranges that starts at this row one block on the query genome, on one
# target sequence (which excludes the windows that run past the end of the
# object), with no gap wider than `tol` bases on either genome?  A query gap
# wider than `tol` is not a link between two ranges.  Strands are not
# considered.

oneBlockWindows <- function(la, w, tol = Inf) {
  qnext <- heads(la$qnext, w)
  qgap  <- heads(la$qgap,  w)
  # Position of each range in its window (1 to w, in target order), and of its
  # successor on the query, which may be outside the window
  pos  <- relist(sequence(lengths(qnext)), qnext)
  succ <- pos + qnext
  # The positions of the ranges of the window, in query order
  ord <- order(heads(la$qrank, w))
  # The window is one block on the query when, in query order, each range is
  # immediately followed by the next one, at most tol bases away.
  followed <- heads(succ[ord], w - 1L) == tails(ord, w - 1L) &
              heads(qgap[ord], w - 1L) <= tol
  all(followed) %in% TRUE &
    lengths(unique(heads(la$tseq, w))) == 1L &
    all(heads(la$tgap, w - 1L) <= tol) %in% TRUE
}

# For each row of a look-ahead table of at least `w` ranges, the name of the
# pattern of the window of `w` ranges that starts at this row (see
# patternName()), or NA when the window is not one block on the query
# genome (see oneBlockWindows()) or has a range on the `*` strand.

nameWindows <- function(la, w, tol = Inf) {
  strand <- heads(la$strand, w)
  valid  <- oneBlockWindows(la, w, tol) & all(strand %in% c("+", "-"))
  name   <- rep(NA_character_, nrow(la))
  if (!any(valid)) return(name)
  strand <- strand[valid]
  # Position of each range in its window (1 to w, in target order), and the
  # positions in query order
  pos <- relist(sequence(lengths(strand)), strand)
  ord <- order(heads(la$qrank[valid], w))
  # Letter of each range: X, A, B... Y in target order, in lower case on the
  # minus strand (computed on the unlisted values, as ifelse() does not work
  # on Lists).
  rangeNames <- c("X", LETTERS[seq_len(w - 2L)], "Y")
  letter <- rangeNames[unlist(pos, use.names = FALSE)]
  minus  <- unlist(strand, use.names = FALSE) == "-"
  letter <- relist(ifelse(minus, tolower(letter), letter), pos)
  # The letters in query order
  name[valid] <- unstrsplit(letter[ord], " ")
  name
}

# Names of the patterns of all windows of the given widths: a DataFrame
# with one row per range and one character column per width (`w3`, `w4`...),
# holding the name of the pattern of the window that starts at this range,
# or NA (see nameWindows()).

windowPatterns <- function(gb, widths, tol = Inf) {
  stopifnot(all(widths >= 2))
  la <- windowLookAhead(gb, max(widths))
  names <- lapply(widths, \(w) nameWindows(la, w, tol))
  names(names) <- paste0("w", widths)
  DataFrame(names)
}

# For each range, whether it is colinear with the next range: the window of
# two ranges that they form reads `X Y` or `y x`.  A range on the `*` strand
# is read on each strand in turn, and the pair is colinear when one of the
# readings is (experimental): two unstranded ranges are colinear when they
# are adjacent in either direction, and an unstranded range and a range on
# the plus strand when they are adjacent in the same order on both genomes.
# Ranges of width zero are placed between the two bases that surround them
# (see precedeZW()).

colinearWithNext <- function(gb, tol = Inf) {
  if (length(gb) == 0) return(logical(0))
  la <- windowLookAhead(gb, 2)
  colinearAs <- function(s) {
    strand <- unlist(la$strand, use.names = FALSE)
    strand[strand %in% "*"] <- s
    la$strand <- relist(strand, la$strand)
    nameWindows(la, 2, tol) %in% c("X Y", "y x")
  }
  colinearAs("+") | colinearAs("-")
}
