# Transpositions (internal functions of findSVs())
#
# A range `A` that moved between the two genomes is seen at two places:
#
#   Target genome:  X Y . . . U A V
#   Query genome:   X A Y . . . U V
#
# - Its payload region is three consecutive ranges `U A V` on one target
#   sequence, such that `U` and `V` are on the same strand and would be
#   colinear if `A` were removed.
# - Its site is two consecutive ranges `X Y` on one target sequence, on the
#   same strand, such that `A` is between them on the query genome, and that
#   `X A Y` would be colinear if `A` were on the same strand as `X` and `Y`.
#
# The site is the payload region of the query genome, and swapping the
# genomes exchanges the two.  `A` can be on either strand, and on any
# sequence.  When one genome has no context for `A`, for instance when it is
# alone on its sequence, only one of the two places is seen.
#
# Unstranded ranges are considered adjacent in either direction
# (experimental).  When orientation is unknown, moving one range over a
# segment can not be told apart from moving the segment over the range, so
# that more ranges are found to be moved: for instance, with the target
# genome `X Y U A V` and the query genome `X A Y U V`, `Y` and `U` are found
# in addition to `A`.
#
# transpositionPlaces() returns a DataFrame with one row per range of `gb`,
# which must be sorted, and two columns: `payload`, the position of `A` on the
# `U` of each payload region, and `site`, the position of `A` on the `X` of
# each site; NA elsewhere.  Ranges separated by more than `tol` unaligned bases
# are not adjacent: `U`, `A` and `V` on the target genome and `U` and `V` on
# the query genome for payload regions; `X` and `Y` on the target genome and
# `X`, `A` and `Y` on the query genome for sites.

#' @include dist2next.R
#' @importFrom GenomicRanges precede
#' @importFrom S4Vectors DataFrame decode
NULL

transpositionPlaces <- function(gb, tol = Inf) {
  n <- length(gb)
  if (n < 2)
    return(DataFrame(payload = rep(NA_integer_, n), site = rep(NA_integer_, n)))
  i <- seq_len(n)
  shift <- function(x, k, fill = NA) c(tail(x, -k), rep(fill, min(k, n)))

  # Offset of the range that each range immediately precedes on the query
  # genome (qnext0), and the same for the next two ranges (qnext1, qnext2).
  # The strand of the query ranges is ignored.
  qnext0 <- precedeZW(gb$query, ignore.strand = TRUE) - i
  qnext1 <- shift(qnext0, 1)
  qnext2 <- shift(qnext0, 2)
  # Unstranded ranges are tested in both directions (experimental).
  strand0 <- as.character(decode(strand(gb)))
  plus    <- strand0 %in% c("+", "*")
  minus   <- strand0 %in% c("-", "*")
  strand1 <- shift(strand0, 1)
  strand2 <- shift(strand0, 2)
  tseq0   <- as.character(decode(seqnames(gb)))
  tseq1   <- shift(tseq0, 1)
  tseq2   <- shift(tseq0, 2)

  # Distances between ranges that must be adjacent (see dist2next()): on the
  # target genome, from range i to i + 1 (tdist0) and from i + 1 to i + 2
  # (tdist1); on the query genome, from range i to range i + 2 (qdist02).
  tdist0  <- dist2next(granges(gb), ignore.strand = TRUE)$dist
  tdist1  <- shift(tdist0, 1, fill = Inf)
  qdist02 <- dist2next(granges(gb$query), step = 2, ignore.strand = TRUE)$dist

  # Payload region U A V: U and V adjacent on the query, that is
  # precede(IPos(c(1, 3, 2))) - 1:3 -> 2, NA, -1 on the plus strand: U
  # precedes V (qnext0 == 2); on the minus strand, V precedes U (qnext2 == -2).
  payload <- ( tseq2   == tseq0   &
               strand2 == strand0 &
               ( (plus  & qnext0 ==  2) |
                 (minus & qnext2 == -2) ) &
               tdist0  <= tol &
               tdist1  <= tol &
               qdist02 <= tol ) %in% TRUE

  # Site X Y: on the plus strand, X precedes the moved range A on the query,
  # and A precedes Y: precede(IPos(c(1, 3))) - 1:2 -> k, NA with A at i + k,
  # and the qnext value of A is (i + 1) - (i + k) = 1 - k.  On the minus
  # strand, Y precedes A and A precedes X: A is at i + 1 + m where m is the
  # qnext value of Y, and the qnext value of A is i - (i + 1 + m) = -1 - m.
  movedPlus  <- i + qnext0
  movedMinus <- i + 1 + qnext1
  sitePlus   <- (plus  & qnext0 !=  1 & qnext0 + qnext0[movedPlus]  ==  1) %in% TRUE
  siteMinus  <- (minus & qnext1 != -1 & qnext1 + qnext0[movedMinus] == -1) %in% TRUE
  moved <- ifelse(sitePlus, movedPlus, ifelse(siteMinus, movedMinus, NA))
  # Distances on the query genome from X to A and from A to Y.
  movedOK <- ifelse(is.na(moved), i, moved)    # Index without NAs
  next1   <- pmin(i + 1, n)
  qdistXA <- ifelse(is.na(moved), NA, distance(gb$query,          gb$query[movedOK], ignore.strand = TRUE))
  qdistAY <- ifelse(is.na(moved), NA, distance(gb$query[movedOK], gb$query[next1],   ignore.strand = TRUE))
  site <- ( tseq1   == tseq0   &
            strand1 == strand0 &
            ( sitePlus | siteMinus ) &
            tdist0  <= tol &
            qdistXA <= tol &
            qdistAY <= tol ) %in% TRUE

  DataFrame(payload = ifelse(payload, i + 1L,            NA_integer_),
            site    = ifelse(site,    as.integer(moved), NA_integer_))
}
