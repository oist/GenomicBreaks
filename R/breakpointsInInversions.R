#' Breakpoints that fall in inversions
#'
#' Counts, for each structural variant, its breakpoint regions that lie within
#' an inversion other than itself.
#'
#' Inversions can be nested, one inside the other, or overlap.  [`iterateSVs()`]
#' finds a nested inversion before the one that contains it, and [`findSVs()`]
#' resolves overlapping inversions (the `Dbl` and `Tpl` patterns) into
#' inversions.  In both cases, breakpoints of one inversion fall in another
#' one: the inner one of two nested inversions has its two breakpoints in the
#' outer one, and each of two overlapping inversions has one breakpoint in the
#' other.  The number of breakpoints that fall in inversions therefore tells
#' how often inversions overlap or are nested, whatever the patterns in which
#' they were found.  Neighbouring inversions (`Twi a b`) have none: the region
#' that they share is at the border of each.
#'
#' A breakpoint region lies within an inversion when all its bases are between
#' the first and the last base of the range of the inversion.  A region of
#' width zero, which is the junction between two bases, lies within an
#' inversion when these two bases do.
#'
#' @param sv Structural variants, as returned by [`findSVs()`] or
#'        [`iterateSVs()`].
#' @param query Count on the _query_ genome instead of the _target_ genome.
#'
#' @return An integer vector with one element per structural variant: the
#' number of its breakpoint regions (`tbreaks`, or `qbreaks` when `query` is
#' `TRUE`) that lie within an inversion (`type` `Inv`) of `sv` other than
#' itself.  A region that lies within several inversions is counted once.
#' Structural variants of all types are counted, so that the result can also
#' tell which transpositions fall in inversions.
#'
#' @note Experimental: the name and the result of this function may change.
#'
#' @family Structural variants
#'
#' @author Claude Opus 5.5 (Anthropic), prompted by Charles Plessy
#'
#' @examples
#' # Nested inversions: the inner one is found first, and both of its
#' # breakpoints fall in the outer one.
#' sv <- iterateSVs(exampleNestedInversions)
#' sv[, c("name", "iteration")]
#' breakpointsInInversions(sv)
#'
#' # Overlapping inversions: one breakpoint of each falls in the other.
#' breakpointsInInversions(findSVs(exampleDoubleInversion1))
#'
#' # Neighbouring inversions: none.
#' breakpointsInInversions(findSVs(permutationVectorToGBreaks(c(1, -2, -3, 4))))
#'
#' # The number of inversion breakpoints that fall in other inversions
#' sum(breakpointsInInversions(sv)[sv$type == "Inv"])
#'
#' @export

breakpointsInInversions <- function(sv, query = FALSE) {
  if (query) {
    breaks <- sv$qbreaks
    ranges <- granges(sv$query)
  } else {
    breaks <- sv$tbreaks
    ranges <- granges(sv)
  }
  regions <- unlist(breaks, use.names = FALSE)
  owner   <- rep(seq_along(sv), lengths(breaks))
  # A region of width zero is the junction between the bases `end` and
  # `start` (end = start - 1): it lies within an inversion when these two
  # bases do.  The probe of a region of width zero therefore covers them.
  probe <- GRanges(seqnames(regions),
                   IRanges(pmin(start(regions), end(regions)),
                           pmax(start(regions), end(regions))))
  inv <- which(sv$type == "Inv")
  hits <- findOverlaps(probe, unstrand(ranges[inv]), type = "within")
  other  <- owner[queryHits(hits)] != inv[subjectHits(hits)]
  inside <- unique(queryHits(hits)[other])
  tabulate(owner[inside], nbins = length(sv))
}
