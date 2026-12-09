#' Flag colinear alignments
#'
#' Flags alignments that are colinear with the next one in sequence order.
#' The flag is added to the first alignment.  Two consecutive alignments are
#' colinear when they are consecutive on the _query_ genome too, in the same
#' orientation: the window of two ranges that they form reads `X Y`, or `y x`
#' on the minus strand, in the notation of [`flagPairs()`], which flags them
#' as `Col`.  The strand of the _query_ ranges is ignored.
#'
#' @note The flags are only valid as long as the Genomic Breaks object is not
#' modified by removing alignments or sorting them in a different order.
#'
#' @param gb [`GBreaks`] object of the pairwise alignment.
#' @param tol Unaligned regions larger than this _tolerance_ threshold will
#'        interrupt colinearity.
#' @param minwidth Remove the intervals whose width smaller than this value.
#' @param details If `TRUE`, adds a `colinearArrangement` column holding the
#'        name of the window of two ranges (`X Y` or `y x`) on the flagged
#'        ranges, and `NA` elsewhere.
#'
#' @note Pay attention that if the `mindwidth` option is passed, some intervals
#' are discarded from the returned object.  This parameter might be removed in
#' the future if too confusing or useless.
#'
#' @section Unstranded ranges (experimental):
#' A range on the `*` strand is read on each strand in turn, and a pair is
#' colinear when one of the readings is: two unstranded ranges are colinear
#' when they are adjacent in either direction, and an unstranded range and a
#' range on the plus strand are colinear when they are adjacent in the same
#' order on both genomes.  This behaviour may change in future versions.
#'
#' Ranges of width zero, such as the mapped regions returned by
#' [`bridgeRegions()`] between adjacent alignments, are placed between the two
#' bases that surround them.
#'
#' @return Returns a modified `GBreaks` object with a new `colinear` metadata
#' column indicating if an alignment is colinear with the next one, and a
#' `colinearArrangement` column if `details` is `TRUE`.
#'
#' @examples
#' flagColinearAlignments(exampleColinear3)
#' flagColinearAlignments(exampleColinear3, details = TRUE)
#'
#' # Ranges on the minus strand
#' gb2 <- exampleColinear3 |> reverse() |> sort(ignore.strand = TRUE)
#' flagColinearAlignments(gb2, details = TRUE)
#'
#' # Colinearity check on strandless objects
#' gb3 <- exampleColinear3
#' gb4 <- gb2
#' strand(gb4) <- strand(gb3) <- "*"
#' flagColinearAlignments(gb3)
#' flagColinearAlignments(gb4)
#'
#' # Ranges that should not coalesce because they are not
#' # ordered properly
#' flagColinearAlignments(exampleNotColinear)
#'
#' @family Flagging functions
#' @family Colinearity functions
#'
#' @author Charlotte West
#' @author Charles Plessy
#'
#' @export
#' @importFrom GenomicRanges GRanges
#' @import IRanges
#' @import Seqinfo
#' @importFrom stats na.omit
#' @include dist2next.R

flagColinearAlignments <- function(gb, tol = Inf, minwidth = 0, details = FALSE) {
  # Drop blocks that are narrower than `minwidth`
  gb <- gb[width(gb) >= minwidth]
  gb <- gb[width(gb$query) >= minwidth]

  # Handle empty objects
  if(length(gb) == 0) {
    gb$colinear <- logical(0)
    if (isTRUE(details)) gb$colinearArrangement <- character(0)
    return(gb)
  }

  # Sort the ranges following the target genome.  The argument
  # ignore.strand = TRUE is set so that alignments on the opposite strand can
  # interrupt colinearity.
  gb <- sort(gb, ignore.strand = TRUE)

  # Colinear pairs: the window that they form reads "X Y" or "y x" (see
  # flagPairs.R and flagArrangements.R).
  pairs <- classifyPairs(gb, tol)
  gb$colinear <- pairs$pairs %in% "Col"
  if (isTRUE(details))
    gb$colinearArrangement <- ifelse(gb$colinear, pairs$name, NA)
  gb
}

#' Filter colinear regions
#'
#' @param gb A [`GBreaks`] object processed with [`flagColinearAlignments`].
#'
#' @param rename Replace range names by their numeric order before subsetting.
#'
#' @family Colinearity functions
#'
#' @returns Returns the `GBreaks` object in which all ranges that are not
#' the central part of an inversion triplet have been discarded.  If the object
#' was missing the `colinear` metadata column, return the object after
#' discarding all of its ranges.
#'
#' @examples
#' filterColinearRegions(flagColinearAlignments(exampleColinear))
#'
#' @export

filterColinearRegions <- function(gb, rename = TRUE) {
  if (is.null(gb$colinear)) return(gb[0])
  if (isTRUE(rename))
    names(gb) <- seq_along(gb)
  flagPos <- which(gb$colinear)
  flagContext <- c(flagPos, flagPos + 1) |> unique() |> sort()
  gb[flagContext]
}
