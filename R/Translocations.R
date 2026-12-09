#' Flag translocations
#'
#' Flag the two places where a range that moved between the two genomes is
#' seen in the order of the _target_ genome: the _payload region_, where the
#' moved range is found on the _target_ genome, and the _site_, where it is
#' found on the _query_ genome.
#'
#' A range `A` moved between the two genomes when, for instance:
#'
#' ```
#' Target genome:  X Y . . . U A V
#' Query genome:   X A Y . . . U V
#' ```
#'
#' * The _payload region_ is a triplet of consecutive ranges `U A V` on one
#'   _target_ sequence, such that `U` and `V` are on the same strand and would
#'   be colinear if `A` were removed.  The `tra` flag is set on `U`.
#' * The _site_ is a pair of consecutive ranges `X Y` on one _target_ sequence,
#'   on the same strand, such that `A` is found between them on the _query_
#'   genome, and that `X A Y` would be colinear if `A` were on the same strand
#'   as `X` and `Y`.  The `trs` flag is set on `X`.
#'
#' Adjacency on the _query_ genome is tested with [`GenomicRanges::precede()`]
#' (`V` immediately precedes `U` on the minus strand), ignoring the strand of the
#' _query_ ranges.
#'
#' `A` can be on either strand, and on any _target_ sequence.  When one of the
#' two genomes has no context for `A`, for instance when it is alone on its
#' sequence, only one of the two flags is set.  When both are set, they
#' designate the same range `A`.  The function therefore detects transpositions
#' of single ranges, whether or not they change sequence.
#'
#' Here is a trivial example of a translocation, where the _query_ genome has
#' no context for the moved range, so that only the payload region is flagged:
#'
#' ```
#' ┌──────────────┬──────────────┬──────────────┐
#' │ chrA:101-200 │ chrA:201-300 │ chrA:301-400 │ (Target genome)
#' └──────────────┴──────────────┴──────────────┘
#'        +               +             +         (Alignment direction)
#' ┌──────────────┬──────────────┬──────────────┐
#' │ chrB:101-200 │ chrC:201-300 │ chrB:301-400 │ (Query genome)
#' └──────────────┴──────────────┴──────────────┘
#' ```
#'
#' @section Unstranded ranges (experimental):
#' Ranges on the `*` strand are considered adjacent in either direction.  When
#' orientation is unknown, moving one range over a segment can not be told
#' apart from moving the segment over the range, so that more ranges are
#' flagged as moved: for instance, with the _target_ genome `X Y U A V` and the
#' _query_ genome `X A Y U V`, `Y` and `U` are flagged in addition to `A`.
#' This behaviour may change in future versions.
#'
#' @note Before version 0.25.0, the site was flagged only with the `both`
#' option, by a `tra` flag on the _query_ ranges, set on the first range of the
#' site in _query_ order.
#'
#' @param gb A `GBreaks()` object.
#' @param tol Ranges separated by more than `tol` unaligned bases are not
#'        considered adjacent: `U`, `A` and `V` on the _target_ genome and `U`
#'        and `V` on the _query_ genome for payload regions; `X` and `Y` on the
#'        _target_ genome and `X`, `A` and `Y` on the _query_ genome for sites.
#' @param details If `TRUE`, adds two columns, `traPayload` and `trsPayload`,
#'        holding the index of the moved range `A` on the ranges that carry the
#'        `tra` and `trs` flags, and `NA` elsewhere.  A payload region and a
#'        site that designate the same moved range have the same index.
#'
#' @return Returns the `GBreaks` object with two extra metadata columns, `tra`
#' and `trs`, flagging the payload regions and the sites, and two more if
#' `details` is `TRUE`.
#'
#' @family Flagging functions
#' @family Translocation functions
#' @family Structural variants
#'
#' @examples
#' flagTranslocations(exampleTranslocation, details = TRUE)
#' # The ranges U and V are separated by 100 bases on the query genome.
#' flagTranslocations(exampleTranslocation, tol = 100)
#' flagTranslocations(exampleTranslocation, tol = 99)
#' flagTranslocations(exampleTranslocation2)
#' plotApairOfChrs(exampleTranslocation)
#'
#' # When the genomes are swapped, the moved range has no context on the
#' # target genome, and only the site is flagged.
#' flagTranslocations(swap(exampleTranslocation, sort = TRUE))
#'
#' # A move along one sequence is seen at both places, which designate the
#' # same moved range.
#' gb <- permutationVectorToGBreaks(c(1, 3, 4, 2, 5))
#' flagTranslocations(gb, details = TRUE)
#'
#' flagTranslocations(exampleDeletion)
#' flagTranslocations(exampleInsertion)
#' flagTranslocations(exampleInsertion |> swap(sort = TRUE))
#' flagTranslocations(sort(reverse(exampleDeletion), ignore.strand = TRUE))
#' flagTranslocations(exampleInversion)
#' flagTranslocations(exampleColinear3)
#'
#' @include dist2next.R
#' @importFrom GenomicRanges precede follow
#' @export

flagTranslocations <- function (gb, tol = Inf, details = FALSE) {
  n <- length(gb)
  if (n < 2) {
    gb$tra <- gb$trs <- Rle(FALSE, n)
    if (isTRUE(details)) gb$traPayload <- gb$trsPayload <- rep(NA_integer_, n)
    return(gb)
  }
  # Enforce sorting, to guarantee colinearity on the _target_ ranges
  if (isFALSE(isSorted(gb))) stop ("Can not run on non-sorted objects.")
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
  tra <- ( tseq2   == tseq0   &
           strand2 == strand0 &
           ( (plus  & qnext0 ==  2) |
             (minus & qnext2 == -2) ) &
           tdist0  <= tol &
           tdist1  <= tol &
           qdist02 <= tol ) %in% TRUE

  # Site X Y: on the plus strand, X precedes the payload A on the query, and
  # A precedes Y: precede(IPos(c(1, 3))) - 1:2 -> k, NA with A at i + k, and
  # the qnext value of A is (i + 1) - (i + k) = 1 - k.  On the minus strand,
  # Y precedes A and A precedes X: A is at i + 1 + m where m is the qnext
  # value of Y, and the qnext value of A is i - (i + 1 + m) = -1 - m.
  payPlus   <- i + qnext0
  payMinus  <- i + 1 + qnext1
  sitePlus  <- (plus  & qnext0 !=  1 & qnext0 + qnext0[payPlus]  ==  1) %in% TRUE
  siteMinus <- (minus & qnext1 != -1 & qnext1 + qnext0[payMinus] == -1) %in% TRUE
  pay <- ifelse(sitePlus, payPlus, ifelse(siteMinus, payMinus, NA))
  # Distances on the query genome from X to A and from A to Y.
  payOK <- ifelse(is.na(pay), i, pay)    # Index without NAs
  next1 <- pmin(i + 1, n)
  qdistXA <- ifelse(is.na(pay), NA, distance(gb$query,        gb$query[payOK], ignore.strand = TRUE))
  qdistAY <- ifelse(is.na(pay), NA, distance(gb$query[payOK], gb$query[next1], ignore.strand = TRUE))
  trs <- ( tseq1   == tseq0   &
           strand1 == strand0 &
           ( sitePlus | siteMinus ) &
           tdist0  <= tol &
           qdistXA <= tol &
           qdistAY <= tol ) %in% TRUE

  gb$tra <- Rle(tra)
  gb$trs <- Rle(trs)
  if (isTRUE(details)) {
    gb$traPayload <- ifelse(tra, i + 1L, NA_integer_)
    gb$trsPayload <- ifelse(trs, as.integer(pay), NA_integer_)
  }
  gb
}

# Positions of the ranges moved by the translocations flagged in `gb`: the
# range after each `tra` flag (the centre of a payload region), and the range
# found on the query genome between the two ranges of each `trs` flag (a
# site).  A range seen at both places is reported once.

translocationPayloads <- function(gb) {
  traPos  <- which(gb$tra) + 1
  trsPos  <- which(gb$trs)
  nxt <- precedeZW(gb$query, ignore.strand = TRUE)
  st  <- decode(strand(gb))
  # Is the site read on the plus strand (X A Y: X precedes A, which precedes
  # Y), or on the minus strand (Y A X: Y precedes A) ?  Unstranded ranges can
  # be read either way.
  viaPlus <- vapply(trsPos, \(X) st[X] != "-" && isTRUE(nxt[nxt[X]] == X + 1), logical(1))
  sitePay <- ifelse(viaPlus, nxt[trsPos], nxt[trsPos + 1])
  sort(unique(c(traPos, sitePay)))
}

#' Show translocations and their flanking blocks.
#'
#' @param gb A [`GBreaks`] object.
#' @param rename Replace range names by their numeric order before subsetting.
#' @param detect Run again `flagTranslocations()` if `TRUE`, else reuse the
#'        `tra` and `trs` flags.  If they are absent, an empty object is
#'        returned.
#'
#' @family Translocation functions
#'
#' @returns Returns the `GBreaks` object in which all ranges that are not
#' part of a payload region (`U A V`), of a site (`X Y`), or the moved range
#' of a site, have been discarded (see [`flagTranslocations()`]).
#'
#' @examples
#' showTranslocations(exampleTranslocation)
#' showTranslocations(swap(exampleTranslocation, sort = TRUE))
#'
#' @export

showTranslocations <- function(gb, rename = TRUE, detect = TRUE) {
  if(isTRUE(detect)) gb <- flagTranslocations(gb)
  if (is.null(gb$tra) || is.null(gb$trs)) return(gb[0])
  if (isTRUE(rename))
    names(gb) <- seq_along(gb)
  traPos <- which(gb$tra)
  trsPos <- which(gb$trs)
  flagContext <- c(traPos, traPos + 1, traPos + 2,
                   trsPos, trsPos + 1,
                   translocationPayloads(gb)) |> unique() |> sort()
  gb[flagContext]
}

#' Extract moved blocks in translocations
#'
#' @param gb A [`GBreaks`] object.
#' @param rename Replace range names by their numeric order before subsetting.
#' @param remove Filter out instead of filtering in.
#' @param detect Run again `flagTranslocations()` if `TRUE`, else reuse the
#'        `tra` and `trs` flags.  If they are absent, an empty object is
#'        returned.
#'
#' @family Translocation functions
#'
#' @returns Returns the `GBreaks` object in which all ranges that are not
#' moved ranges have been discarded: the centre of each payload region, and
#' the range found between the two ranges of each site on the _query_ genome
#' (see [`flagTranslocations()`]).  A range found by both flags is returned
#' once.  With `remove = TRUE`, the moved ranges are discarded instead.
#'
#' @examples
#' filterTranslocations(exampleTranslocation)
#' filterTranslocations(remove = TRUE, exampleTranslocation)
#' filterTranslocations(swap(exampleTranslocation, sort = TRUE))
#'
#' @export

filterTranslocations <- function(gb, rename = TRUE, remove = FALSE, detect = TRUE) {
  if(isTRUE(detect)) gb <- flagTranslocations(gb)
  if (is.null(gb$tra) || is.null(gb$trs)) return(gb[0])
  if (isTRUE(rename))
    names(gb) <- seq_along(gb)
  flagPos <- translocationPayloads(gb)
  if (isTRUE(remove)) {
    # gb[-integer(0)] would return an empty object.
    if (length(flagPos) == 0) return(gb)
    flagPos <- -(flagPos)
  }
  gb[flagPos]
}

#' Remove translocations
#'
#' @param gb A [`GBreaks`] object.
#' @param detect Run again `flagTranslocations()` if `TRUE`, else reuse the
#'        `tra` and `trs` flags.  If they are absent, an empty object is
#'        returned.
#'
#' @family Translocation functions
#' @family modifier functions
#'
#' @returns Returns the `GBreaks` object after removing the moved ranges
#' (see [`filterTranslocations()`]) and coalescing the resulting collinear
#' ranges.
#'
#' @examples
#' removeTranslocations(exampleTranslocation)
#' removeTranslocations(swap(exampleTranslocation, sort = TRUE))
#'
#' @export

removeTranslocations <- function(gb, detect = TRUE) {
  if (length(gb) < 3) return(gb)
  if (isTRUE(detect)) gb <- flagTranslocations(gb)
  if (is.null(gb$tra) || is.null(gb$trs)) return(gb[0])
  traPos <- translocationPayloads(gb)
  if (length(traPos) == 0) return(gb)
  coalesce_contigs(gb[-traPos])
}
