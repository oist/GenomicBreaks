#' Zoom on a region of a pairwise alignment
#'
#' Subsets a [`GBreaks`] object to the alignments that lie in a region of both
#' genomes, such as a structural variant found by [`findSVs()`] and its
#' surroundings, and cuts them at the borders of the region.  The result can be
#' given to the plot functions, to look at a structural variant in the object
#' in which it was found, or in the alignments before they were coalesced.
#'
#' @details The region is given by a `GBreaks` object: its _target_ range and
#' its _query_ range, each extended on both sides by `expand` times its width.
#' When `region` has several ranges, such as several structural variants, they
#' are merged with [`range()`][range,GBreaks-method]: the region goes from the
#' first to the last base that they cover on each genome.  They must be on one
#' pair of sequences.  The sequence names of the region must be those of `gb`
#' on each genome, which can differ between the two genomes: `zoomOn()` warns
#' when one of them is not a sequence of `gb`, as nothing can then be in the
#' region.  On a plot of the _query_ coordinates against the _target_
#' coordinates, the region is a rectangle, and `zoomOn()` crops the plot to it:
#' an alignment is kept when part of it is in the region on both genomes, and
#' only that part is kept.
#'
#' Alignments are cut as if they had no gaps: a cut at a given fraction of the
#' _target_ range cuts the _query_ range at the same fraction, from its start on
#' the plus strand and from its end on the minus strand.  The `score`, if any,
#' is scaled to the fraction that is kept, as in [`slidingWindow()`]; the other
#' metadata columns are those of the uncut alignments.
#'
#' The flanks of an inversion are next to it on both genomes, so the region
#' shows them.  The flanks of a moved range are elsewhere on one of the
#' genomes: the region of a transposition shows them only when the two places
#' of the moved range are close enough to be in it.
#'
#' @section Unstranded ranges (experimental):
#' The orientation of an alignment on the `*` strand is unknown: its _target_
#' and _query_ ranges are cut independently, each at the borders of the region
#' on its genome.
#'
#' @param gb A [`GBreaks`] object.
#' @param region A `GBreaks` object, such as one or several structural variants
#'        found by [`findSVs()`] or [`iterateSVs()`].
#' @param expand Width added on each side of the region, as a multiple of its
#'        width on each genome.
#'
#' @return A `GBreaks` object, sorted, with the parts of the alignments of `gb`
#' that are in the region.
#'
#' @author Claude Fable 5.2 (Anthropic), prompted by Charles Plessy
#'
#' @family Structural variants
#' @family modifier functions
#'
#' @examples
#' sv <- findSVs(exampleInversion)
#' # The inversion with part of its flanks
#' zoomOn(exampleInversion, sv, expand = 0.5)
#' zoomOn(exampleInversion, sv, expand = 0.5) |> plotApairOfChrs()
#' # The inverted range only
#' zoomOn(exampleInversion, sv, expand = 0)
#'
#' # A structural variant found after removing another one, in the original
#' # object
#' sv <- iterateSVs(exampleNestedInversions)
#' sv
#' zoomOn(exampleNestedInversions, sv[2], expand = 0.1)
#' # Several structural variants: the region spans them.
#' zoomOn(exampleNestedInversions, sv, expand = 0.1)
#'
#' @importFrom S4Vectors decode
#' @export

zoomOn <- function(gb, region, expand = 1) {
  if (length(region) == 0 || is.null(region$query))
    stop("'region' must be a GBreaks object of one range or more.")
  if (length(region) > 1) {
    # One range per pair of sequences: on one pair, the region spans them all.
    region <- range(as(region, "GBreaks"))
    if (length(region) > 1)
      stop("The ranges of 'region' are on ", length(region), " pairs of sequences: ",
           "zoom on each pair separately.")
  }
  if (!is.numeric(expand) || length(expand) != 1 || is.na(expand) || expand < 0)
    stop("'expand' must be one non-negative number.")
  if (length(gb) == 0) return(gb)
  # The region on one genome: sequence, start and end
  window <- function(r) {
    pad <- ceiling(expand * width(r))
    list(seq = as.character(seqnames(r)), start = max(1, start(r) - pad), end = end(r) + pad)
  }
  tw <- window(granges(region))
  qw <- window(region$query)
  # A region on a sequence that the object does not have selects nothing,
  # for instance when the sequences of the two genomes have different names.
  if (! tw$seq %in% seqlevels(gb))
    warning("The target sequence of 'region' (", tw$seq, ") is not a sequence of ",
            "the target genome of 'gb'.", call. = FALSE)
  if (! qw$seq %in% seqlevels(gb$query))
    warning("The query sequence of 'region' (", qw$seq, ") is not a sequence of ",
            "the query genome of 'gb'.", call. = FALSE)
  # The alignments that overlap the region on both genomes
  keep <- as.vector(seqnames(gb) == tw$seq & start(gb) <= tw$end & end(gb) >= tw$start &
                    seqnames(gb$query) == qw$seq &
                    start(gb$query) <= qw$end & end(gb$query) >= qw$start)
  gb <- gb[keep]
  if (length(gb) == 0) return(gb)
  tStart <- start(gb); tWidth <- width(gb)
  qStart <- start(gb$query); qEnd <- end(gb$query); qWidth <- width(gb$query)
  st <- decode(strand(gb))
  # The part of each alignment that is in the region, as fractions of its
  # length, counted from the start of its target range.  The same fractions
  # are counted from the start of the query range on the plus strand, and from
  # its end on the minus strand.
  tFrom <- (pmax(tw$start, tStart) - tStart) / tWidth
  tTo   <- (pmin(tw$end, end(gb)) - tStart + 1) / tWidth
  qFrom <- (pmax(qw$start, qStart) - qStart) / qWidth
  qTo   <- (pmin(qw$end, qEnd) - qStart + 1) / qWidth
  minus <- st == "-"
  unstranded <- st == "*"
  from <- pmax(tFrom, ifelse(minus, 1 - qTo,   qFrom))
  to   <- pmin(tTo,   ifelse(minus, 1 - qFrom, qTo))
  # Alignments on the `*` strand: each range is cut on its own genome.
  tFrom <- ifelse(unstranded, tFrom, from)
  tTo   <- ifelse(unstranded, tTo,   to)
  qFrom <- ifelse(unstranded, qFrom, ifelse(minus, 1 - to,   from))
  qTo   <- ifelse(unstranded, qTo,   ifelse(minus, 1 - from, to))
  newTStart <- tStart + round(tFrom * tWidth)
  newTEnd   <- tStart + round(tTo   * tWidth) - 1
  newQStart <- qStart + round(qFrom * qWidth)
  newQEnd   <- qStart + round(qTo   * qWidth) - 1
  # Alignments that pass by a corner of the region have no part in it.
  keep <- newTEnd >= newTStart & newQEnd >= newQStart
  if (!is.null(score(gb))) {
    scaled <- round(score(gb) * (newTEnd - newTStart + 1) / tWidth)
    score(gb) <- if (is.integer(score(gb))) as.integer(scaled) else scaled
  }
  gb <- gb[keep]
  # Narrow the ranges; the starts and ends stay within the original ranges.
  query <- gb$query
  ranges(gb)    <- IRanges(newTStart[keep], newTEnd[keep])
  ranges(query) <- IRanges(newQStart[keep], newQEnd[keep])
  gb$query <- query
  sort(gb, ignore.strand = TRUE)
}
