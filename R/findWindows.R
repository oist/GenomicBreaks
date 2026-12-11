#' Find the windows between colinear flanks
#'
#' Finds the windows of consecutive ranges of a [`GBreaks`] object that start
#' and end with colinear flanks, whatever the order and orientation of the
#' ranges between them, and reports each window with its pattern.
#' [`findSVs()`] searches an object for the patterns of a list; `findWindows()`
#' tells which patterns the object has, on the list or not (experimental).
#'
#' @details A window is made of consecutive ranges on the _target_ genome, as
#' in [`findSVs()`]: it starts and ends with a _flank_, `X` and `Y`, and the
#' ranges between the flanks are called `A`, `B`, `C`... in _target_ order.  Its
#' pattern is the order of its ranges on the _query_ genome, read in the
#' direction of the flanks, with each range in upper case when it has the same
#' orientation as the flanks, and in lower case otherwise.
#'
#' `findWindows()` reports the windows that:
#'
#' - are one block on each genome: their ranges are consecutive on one
#'   sequence of the _target_ genome and on one sequence of the _query_ genome;
#' - have colinear flanks: `X` and `Y` are at the two ends of the block on
#'   the _query_ genome too, on the same strand and in the order of that
#'   strand, so that the pattern reads `X ... Y`;
#' - have no colinear neighbours: every junction between two of their ranges is
#'   a breakpoint;
#' - are minimal: they contain no smaller window with these properties.
#'
#' The windows are found without a list of patterns.  The `name` column tells
#' which patterns are in the list of [`structuralVariantPatterns()`].  The
#' patterns that are not can be ones that transpositions explain, such as
#' `X B A Y`, where `findSVs()` finds two exchanged neighbours, or ones that
#' `findSVs()` does not explain, such as `X a b c Y`.
#'
#' A window that contains a smaller one is not reported.  It can be found
#' after the removal of the rearranged ranges of the smaller one, with
#' `removeSVs()`, which takes the windows found by `findWindows()` like the
#' structural variants found by `findSVs()`.
#'
#' @note Coalesce the object first, with [`coalesce_contigs()`]: the windows
#' that contain colinear neighbours are not reported.  As for [`findSVs()`],
#' the object must be a one-to-one alignment: `findWindows()` warns when
#' ranges overlap.  Ranges on the `*`
#' strand are in no window.  A transposition is seen as a window only when
#' the two places of the moved range are within one, as for two exchanged
#' neighbours (`X B A Y`): a range moved to another sequence is in no window,
#' and only [`findSVs()`] finds it.
#'
#' @param gb A [`GBreaks`] object, sorted (see [`isSorted()`]).
#' @param maxCentral Largest number of ranges between the flanks of a window.
#' @param tol Ranges separated by more than `tol` unaligned bases, on either
#'        genome, are not consecutive.
#'
#' @return A `GBreaks` object with one range per window.  Its _target_ range
#' and its `query` range cover the ranges between the flanks on each genome,
#' and its strand is the strand of the flanks, as the ranges between them can
#' have both orientations (the structural variants of [`findSVs()`] are on the
#' strand of their rearranged ranges).  Metadata columns:
#'
#' - `score`: the width on the _target_ genome;
#' - `pattern`: the pattern of the window, with its flanks, such as
#'   `X a b c Y`;
#' - `name`: the name of the structural variants that [`findSVs()`] finds with
#'   this pattern, such as `Twi a b`, or `NA` when the pattern is not in the
#'   list of [`structuralVariantPatterns()`];
#' - `tbreaks`, `qbreaks`: [`GenomicRanges::GRangesList`] objects of the
#'   junctions of the window on each genome, sorted along each genome: the
#'   bases between two ranges of the window that are neighbours on that
#'   genome, as a range of width zero when they are adjacent;
#' - `index`: an [`IRanges::IRanges`] object of the positions in `gb` of the
#'   ranges between the flanks.
#'
#' The windows are ordered by the position of their left flank.
#'
#' @author Claude Fable 5.2 (Anthropic), prompted by Charles Plessy
#'
#' @family Structural variants
#'
#' @examples
#' # An inversion: the pattern is in the list
#' findWindows(exampleInversion)
#'
#' # Three neighbouring inversions: findSVs() has no pattern for them
#' gb <- permutationVectorToGBreaks(c(1, -2, -3, -4, 5))
#' findSVs(gb)
#' w <- findWindows(gb)
#' w
#' w$tbreaks
#'
#' # Two exchanged neighbours: a window that findSVs() explains by a
#' # transposition
#' gb <- permutationVectorToGBreaks(c(1, 3, 2, 4))
#' findWindows(gb)
#' findSVs(gb)
#'
#' # Windows that contain a smaller one are found once it is removed
#' w <- findWindows(exampleNestedInversions)
#' w
#' findWindows(removeSVs(exampleNestedInversions, w))
#'
#' # The patterns of an object, most frequent first, and the windows whose
#' # pattern is not in the list
#' gb <- permutationVectorToGBreaks(c(1, -2, 3, 5, 4, 6, -7, 8, -9, -10, -11, 12))
#' w <- findWindows(gb)
#' sort(table(w$pattern), decreasing = TRUE)
#' w[is.na(w$name)]
#'
#' @export

findWindows <- function(gb, maxCentral = 8, tol = Inf) {
  if (length(gb) >= 2 && isFALSE(isSorted(gb)))
    stop("Can not run on non-sorted objects.")
  warnIfOverlapping(gb)
  # The central ranges are named with the letters A to W.
  if (!is.numeric(maxCentral) || length(maxCentral) != 1 || is.na(maxCentral) ||
      maxCentral < 1 || maxCentral > 23)
    stop("'maxCentral' must be a number between 1 and 23.")
  widths  <- seq_len(maxCentral) + 2L
  widths  <- widths[widths <= length(gb)]
  windows <- windowTable(gb, widths, tol)
  w <- svRanges(gb, svTable(first  = windows$start + 1L,
                            last   = windows$start + windows$width - 2L,
                            strand = windows$strand,
                            type   = rep("Inv", nrow(windows)),
                            name   = windows$pattern,
                            tfrom  = heads(windows$inTarget, -1L),
                            tto    = tails(windows$inTarget, -1L),
                            qfrom  = heads(windows$inQuery,  -1L),
                            qto    = tails(windows$inQuery,  -1L)))
  listed    <- structuralVariantPatterns()
  w$type    <- NULL
  w$pattern <- w$name
  w$name    <- listed$name[match(w$pattern, listed$pattern)]
  w[, c("query", "score", "pattern", "name", "tbreaks", "qbreaks", "index")]
}

# The minimal windows of the given widths that have colinear flanks and no
# colinear neighbours (see findWindows()): a DataFrame with the position of
# their left flank (`start`), their `width`, their `pattern` read in the
# direction of the flanks, the `strand` of the flanks, and the positions of
# their ranges in target order (`inTarget`) and in query order (`inQuery`).

windowTable <- function(gb, widths, tol = Inf) {
  none <- DataFrame(start = integer(0), width = integer(0), pattern = character(0),
                    strand = character(0), inTarget = IntegerList(), inQuery = IntegerList())
  if (length(widths) == 0) return(none)
  # The names of the windows of all widths, and of the pairs, in one pass
  names <- windowPatterns(gb, c(2L, widths), tol)
  found <- do.call(rbind, lapply(widths, \(w) {
    name <- names[[paste0("w", w)]]
    i    <- which(grepl("^X .* Y$", name) | grepl("^y .* x$", name))
    DataFrame(start = i, width = rep(w, length(i)), name = name[i])
  }))
  # No colinear neighbours: no pair of the window reads X Y or y x.
  colinear <- cumsum(c(0L, names$w2 %in% c("X Y", "y x")))
  found <- found[colinear[found$start + found$width - 1L] == colinear[found$start], ]
  # Minimal: no smaller window within
  spans   <- IRanges(found$start, width = found$width)
  within  <- findOverlaps(spans, spans, type = "within")
  smaller <- width(spans)[queryHits(within)] < width(spans)[subjectHits(within)]
  found   <- found[!seq_len(nrow(found)) %in% subjectHits(within)[smaller], ]
  if (nrow(found) == 0) return(none)
  found <- found[order(found$start), ]
  plus     <- grepl("^X ", found$name)
  inTarget <- as(IRanges(found$start, width = found$width), "IntegerList")
  qrank    <- rank(unstrand(zeroWidthAsPoints(gb$query)), ties.method = "first")
  inQuery  <- inTarget[order(relist(qrank[unlist(inTarget)], inTarget))]
  DataFrame(start    = found$start,
            width    = found$width,
            pattern  = ifelse(plus, found$name, otherStrandName(found$name)),
            strand   = ifelse(plus, "+", "-"),
            inTarget = unname(inTarget),
            inQuery  = unname(inQuery))
}
