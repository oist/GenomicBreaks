#' Make Oxford Plots
#'
#' Takes a [`GBreaks`] object and prepares an Oxford (macrosynteny) of the
#' coordinates of the _query_ ranges against the _target_ ranges after
#' concatenating them.
#'
#' @param gb A `GBreaks` object
#' @param sp1Name Name of the first species (default: sp1)
#' @param sp2Name Name of the second species (default: sp2)
#' @param sp1ChrArms A `GBreaks` object of chromosome arms in sp1 genome
#' @param sp2ChrArms A `GBreaks` object of chromosome arms in sp2 genome
#' @param type The type of the plot (`point`, `line` or `none`)
#' @param size The size of the plotted dots, or the width of the plotted
#'        segments.
#' @param diag Diagonalise the plot by reordering the _query_ sequence levels
#'        (see [`orderQuerySeqLevels()`]) and, when there is more than one,
#'        by reverse-complementing those that are aligned in the opposite
#'        orientation (see [`orientQuerySeqLevels()`]).  The names of the
#'        reverse-complemented sequences are followed by `(-)`.  Instead of
#'        `TRUE`, `diag` can be a `GBreaks` object, such as the one from which
#'        `gb` was extracted: the _query_ sequences that are
#'        reverse-complemented in its plot are then reverse-complemented in
#'        this one, even if it shows only one of them, so that the two plots
#'        can be compared.
#' @param col Colour of the plotted dots or lines by `strand` (default),
#'        `seqnames` or `score`.
#'
#' @return Returns a `ggplot2` object that can be further modified using the
#' `+` operator.  Use `type = 'none'` to receive an object without _geom_
#' layer.  The _query_ coordinates and the strands of its data are those of
#' the plot, that is, of the reverse complement for the _query_ sequences that
#' `diag` reverse-complemented.  The `text` column of its data gives the
#' coordinates of each alignment in `gb`: the _target_ range with its strand,
#' then the _query_ range.  It is mapped to an aesthetic of the same name, which
#' `ggplot2` does not draw, and which interactive plots display when the
#' pointer is on an alignment (see [`oxfordPlotToPlotly()`]).
#'
#' @author Aleksandra Bliznina
#' @author Charles Plessy
#'
#' @family plot functions
#'
#' @examples
#' makeOxfordPlots(exampleTranslocation)
#' makeOxfordPlots(exampleTranslocation, type = "p")
#'
#' # chrQ2 is aligned in the opposite orientation and carries an inversion
#' # longer than its flanks.  It is reverse-complemented when diagonalising.
#' gb <- permutationVectorToGBreaks(c(1, 2, 3, -8, 5, 6, 7, -4), qsplit = c(3, 5))
#' makeOxfordPlots(gb)
#' makeOxfordPlots(gb, diag = FALSE)
#'
#' # Zoomed on the inversion, chrQ2 is not reverse-complemented, as it is the
#' # only query sequence of the plot.  To compare with the plot of the whole
#' # object, orient it as in that plot.
#' sv  <- iterateSVs(gb)
#' inv <- zoomOn(gb, sv[sv$type == "Inv"], expand = 0.2)
#' makeOxfordPlots(inv)
#' makeOxfordPlots(inv, diag = gb)
#'
#' @import ggplot2
#' @importFrom S4Vectors DataFrame
#' @export

makeOxfordPlots <- function (gb, sp1Name = "target", sp2Name = "query",
                             sp1ChrArms = NULL, sp2ChrArms = NULL,
                             type = c("line", "point", "none"), size = 1,
                             diag = TRUE, col = c("strand", "seqnames", "score")) {

  if (length(gb) == 0) return(ggplot())

  col  <- match.arg(col)
  type <- match.arg(type)
  if (! (isTRUE(diag) || isFALSE(diag) || inherits(diag, "GBreaks")))
    stop("'diag' must be TRUE, FALSE or a GBreaks object.")

  if (sp1Name == "target") {
    possibleName <- unique(genome(gb))
    if (length(possibleName) == 1 & ! is.na(possibleName))
    sp1Name <- possibleName
  }

  if (sp2Name == "query") {
    possibleName <- unique(genome(gb$query))
    if (length(possibleName) == 1 & ! is.na(possibleName))
      sp2Name <- possibleName
  }

  # Coordinates of the alignments in the input object, before merging and
  # reverse-complementing sequences.  They are not drawn: interactive plots
  # show them when the pointer is on an alignment (see oxfordPlotToPlotly()).
  text <- paste0(as.character(gb), "<br>", as.character(gb$query))

  # Discard seqlevels not in use
  seqlevels(gb)       <- seqlevelsInUse(gb)
  seqlevels(gb$query) <- seqlevelsInUse(gb$query)

  # Ensure we have sequence lengths.  The missing lengths of the query
  # sequences are taken from the reference object if there is one, so that the
  # coordinates of their reverse complements are the same as in its plot.
  if (inherits(diag, "GBreaks")) {
    diag <- forceSeqLengths(diag)
    refLengths <- seqlengths(diag$query)[seqlevels(gb$query)]
    missingLengths <- is.na(seqlengths(gb$query)) & ! is.na(refLengths)
    if (any(missingLengths)) {
      query <- gb$query
      seqlengths(query)[missingLengths] <- refLengths[missingLengths]
      gb$query <- query
    }
  }
  gb <- forceSeqLengths(gb)

  # Reverse-complement the query sequences aligned in the opposite orientation
  # in `gb`, or in the reference object, unless it has only one query
  # sequence, so that its coordinates remain the original ones.
  flippedSeqLevels <- function(gb) {
    if (length(seqlevelsInUse(gb$query)) < 2) return(character(0))
    orientation <- orientQuerySeqLevels(gb)
    names(orientation)[orientation == -1]
  }
  flipped <- character(0)
  if (isTRUE(diag))              flipped <- flippedSeqLevels(gb)
  if (inherits(diag, "GBreaks")) flipped <- flippedSeqLevels(diag)
  toFlip <- as.character(seqnames(gb$query)) %in% flipped
  if (any(toFlip)) gb[toFlip] <- reverse(gb[toFlip], query = TRUE)

  # Merge seq levels if needed.
  mergeSeqLevelsIfMany_and_convert_to_DF <- function(gr, seqs, name) {
    if (length(seqlevelsInUse(gr)) == 1) {
      DataFrame(
        seqnames = seqnames(gr),
        start = start(gr),
        end = end(gr),
        strand = strand(gr))
    } else {
      mergeSeqLevels_to_DF(gr, seqs, name)
    }
  }

  targetMerged <- mergeSeqLevelsIfMany_and_convert_to_DF(gb,       seqlevelsInUse(gb),       sp1Name)

  if(! isFALSE(diag)) {
    newOrder <- orderQuerySeqLevels_DF_GR(targetMerged, gb$query)
    seqlevels(gb$query) <- seqlevels(gb$query)[newOrder]
  }

  queryMerged  <- mergeSeqLevelsIfMany_and_convert_to_DF(gb$query, seqlevelsInUse(gb$query), sp2Name)

  breaks <- list()
  ticks  <- list()
  labels <- list()

  ## This is needed to silence "no visible binding for global variable" NOTEs
  start <- query.start <- end <- query.end <- seqnames <- NULL
  ## This is needed to build the data frame below regardless a score exists.
  if (is.null(score(gb))) score(gb) <- NA
  ## plot main data
  p <- ggplot(data.frame(      start = targetMerged$start,
                                 end = targetMerged$end,
                              strand = targetMerged$strand,
                         query.start = ifelse(strand (gb) == "+", queryMerged$start, queryMerged$end),
                           query.end = ifelse(strand (gb) == "+", queryMerged$end,   queryMerged$start),
                            seqnames = seqnames(gb),
                               score = score(gb),
                                text = text)) +
    aes(x = start, y = query.start, xend = end, yend = query.end, text = text)

  if (type == "point")
    p <- p + geom_point(aes(colour = .data[[col]]), shape = 20, size = size)

  if (type == "line")
    p <- p + geom_segment(aes(colour = .data[[col]]),
                          lineend   = "round",
                          linewidth = size)

  ## add title of the plot
  p <- p + ggtitle(paste(sp1Name, "vs", sp2Name, "macrosynteny plot")) +
    theme(plot.title = element_text(hjust = 0.5))

  ## add x and y labels
  p <- p + labs(x = unique(targetMerged$seqnames),
                y = unique(queryMerged$seqnames))

  ## add breaks
  calcBreakPosition <- function(gr) {
    # list of seqlengths, starting with zero
    lengths <- c(0,seqlengths(gr)[seqlevelsInUse(gr)])
    # Return the position of the boundary of each seqlengths
    # in the context of the merged object
    lengths |> unname()|> cumsum()
  }
  calcLabelPosition <- function(breakPos) {
    # Return the position of the midpoint of each seqlengths
    # in the context of the merged object
    breakPos |> zipWithNext() |> as.data.frame() |>
      rowMeans() |> head(-1)
  }

  if (is.null(sp1ChrArms)) {
    breaks$sp1 <- calcBreakPosition(gb)
    ticks$sp1  <- calcLabelPosition(breaks$sp1)
    labels$sp1 <- seqlevelsInUse(gb)
  } else {
    breaks$sp1 <- end(sp1ChrArms)
    labels$sp1 <- as.character(round(breaks$sp1 / 10**6, 1))
  }
  p <- p +
    scale_x_continuous(expand = c(0, 0), minor_breaks = NULL,
                       breaks = breaks$sp1, labels = NULL, position = 'top',
                       sec.axis = dup_axis(breaks=ticks$sp1, labels=labels$sp1))

  if (is.null(sp2ChrArms)) {
    breaks$sp2 <- calcBreakPosition(gb$query)
    ticks$sp2  <- calcLabelPosition(breaks$sp2)
    labels$sp2 <- seqlevelsInUse(gb$query)
    # Follow the names of the reverse-complemented sequences with " (-)", and
    # the other names with an invisible text of the same width, so that the
    # names stay aligned whatever the font (padding with spaces would align
    # them only in fixed-width fonts).
    if (any(labels$sp2 %in% flipped))
      labels$sp2 <- lapply(labels$sp2, \(name)
        if (name %in% flipped) bquote(paste(.(name), " (-)"))
        else                   bquote(paste(.(name), phantom(" (-)")))
      ) |> as.expression()
  }
  else {
    breaks$sp2 <- end(sp2ChrArms)
    labels$sp2 <- as.character(round(breaks$sp2 / 10**6, 1))
  }
  p <- p +
    scale_y_continuous(expand = c(0, 0), minor_breaks = NULL,
                       breaks = breaks$sp2, labels = NULL, position = 'right',
                       sec.axis = dup_axis(breaks=ticks$sp2, labels=labels$sp2)) +
    coord_fixed()

  if (col == 'seqnames')
    p <- p + theme(legend.position="none")

  p
}
