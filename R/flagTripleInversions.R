#' Flag triple overlapping inversions
#'
#' Flag ranges that start a window in which three overlapping inversions moved
#' the central ranges, and the two flanking ranges did not move.
#'
#' The windows have 4 or 5 central ranges between two flanks `X` and `Y`, and
#' all their junctions are broken.  Their arrangements, enumerated by
#' `data-raw/StructuralVariantArrangements.R`, are those that:
#'
#' 1. need exactly three inversions;
#' 2. can not be explained by two events when a transposition of a segment,
#'    inverted or not, counts as one event, like an inversion;
#' 3. do not split into independent rearrangements;
#' 4. have their three inversions linked by partial overlaps in every minimal
#'    scenario, as the two inversions of [`flagDoubleInversions()`]: at least
#'    two of the three pairs of inversions cross (they are neither disjoint
#'    nor nested).
#'
#' There are 8 such arrangements with 4 central ranges (5 breakpoints for 3
#' inversions, so one breakpoint is reused) and 18 with 5 central ranges (6
#' breakpoints, no reuse), each in two readings, one per strand of the
#' _query_ genome.  No arrangement with 3 central ranges qualifies: those that
#' need three inversions can also be explained by one inversion and one
#' transposition, except `X a b c Y`, which is three separate inversions.
#'
#' The flag is set on range `X`.  All the ranges of the window must be on the
#' same _target_ sequence, and their strand must be known (not `*`).  The
#' windows are found by the same look-ahead tests as in
#' [`flagDoubleInversions()`], generated from the arrangements.
#'
#' @note The arrangements depend on modelling choices.  A transposition counts
#' as one event, like an inversion: if it counted as two, as a block
#' interchange does in the double-cut-and-join model, some windows of 4
#' central ranges would be explained equally well by one inversion and one
#' transposition.  The minimal scenarios are not required to keep the
#' intervals of ranges that are consecutive in both genomes together, and
#' most of the windows contain such intervals.  This function is not used by
#' [`flagAll()`].
#'
#' @param gb A [`GBreaks`] object.
#' @param tol Ranges separated by more than `tol` unaligned bases on either
#'        genome are not considered adjacent.
#' @param details Add a `TplArrangement` metadata column with the name of the
#'        matching arrangement: the ranges of the window in _query_ order,
#'        where `X` and `Y` are the flanks, `A`, `B`, `C`... are the central
#'        ranges in _target_ order, and lower case means the minus strand.
#'
#' @return Returns the `GBreaks` object with an extra `Tpl` metadata column.
#'
#' @family Flagging functions
#' @family Inversion functions
#' @family Structural variants
#'
#' @author Claude Opus 5.5 (Anthropic), prompted by Charles Plessy
#'
#' @examples
#' # Target genome X A B C D Y, query genome X b c d a Y
#' gb <- permutationVectorToGBreaks(c(1, -5, -2, -3, -4, 6))
#' flagTripleInversions(gb, details = TRUE)
#'
#' # The same window, with the query genome read on its other strand
#' reverse(gb, query = TRUE) |>
#'   sort(ignore.strand = TRUE) |>
#'   flagTripleInversions(details = TRUE)
#'
#' # Double inversions are not triple inversions
#' flagTripleInversions(exampleDoubleInversion1)
#'
#' @export

flagTripleInversions <- function(gb, tol = Inf, details = FALSE) {
  if (length(gb) >= 6 && isFALSE(isSorted(gb)))
    stop ("Can not run on non-sorted objects.")
  matched <- flagArrangements(gb, tripleInversionArrangements, tol = tol)
  gb$Tpl <- Rle(!is.na(matched))
  if (isTRUE(details)) gb$TplArrangement <- matched
  gb
}
