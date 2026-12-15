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
#'        `seqnames`, `score`, or (experimental) the name of any other
#'        metadata column of `gb`, such as one made with
#'        [svTypeOfAlignments()].
#' @param resolution Simplify the plot so that it looks the same as the
#'        complete one in an image where the longest axis has this number of
#'        pixels (see the section _Simplification_).  The default, `NULL`,
#'        plots each alignment.
#' @param minPixels With `resolution`, remove the lines that are shorter than
#'        this number of pixels after the simplification.  The default, `0`,
#'        removes none.
#'
#' @section Simplification:
#' Each alignment is one line of the plot, however short: with tens of
#' thousands of alignments, the files saved in vector formats (SVG, PDF) are
#' heavy and slow to display, although most lines are too short or too close
#' to each other to be told apart.  `resolution` gives the size of the
#' smallest detail that needs to be drawn, the _pixel_: the length of the
#' longest axis divided by `resolution`.  A value of 10,000 is enough for a
#' figure of 18 cm at 1,400 pixels per inch, or a poster of 84 cm (A0 format)
#' at 300 pixels per inch.
#'
#' The lines that are on the same diagonal (less than one pixel apart across
#' it), between the same sequences and of the same colour, are replaced by one
#' line when the gaps between them are shorter than one pixel.  The new line
#' goes from the start of the first one to the end of the last one, so that
#' the lines that are not merged are not changed, and that the new lines pass
#' at less than one pixel of the ones that they replace.  With
#' `type = "point"`, one point is kept per pixel and per colour.  With
#' `col = "score"`, only alignments of the same score are merged: prefer the
#' other colours.
#'
#' A line shorter than one pixel is drawn as a dot of the width of the line,
#' which can be much wider than the sequences that it represents.  In
#' comparisons of closely related genomes, many of these dots are isolated
#' alignments, away from the diagonals.  `minPixels = 1` removes them, which
#' further reduces the size of the files, but it also removes the short
#' alignments that are informative: do not use it on plots that are mostly
#' made of dots, such as comparisons of distant genomes.  See [`keepLinked()`]
#' for another way to remove isolated alignments, which considers their
#' neighbours instead of their length.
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
#' With `resolution`, the data has one row per line.  For a line that replaces
#' several alignments, the text gives the ranges that they span on each
#' genome and their number, and the score is the sum of their scores.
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
#' # In an image of 50 pixels, the gaps between the alignments could not be
#' # seen: the alignments that follow each other are drawn as one line.
#' makeOxfordPlots(gb, resolution = 50)
#' makeOxfordPlots(gb, resolution = 50)$data
#'
#' @import ggplot2
#' @importFrom S4Vectors DataFrame
#' @export

makeOxfordPlots <- function (gb, sp1Name = "target", sp2Name = "query",
                             sp1ChrArms = NULL, sp2ChrArms = NULL,
                             type = c("line", "point", "none"), size = 1,
                             diag = TRUE, col = "strand",
                             resolution = NULL, minPixels = 0) {

  if (length(gb) == 0) return(ggplot())

  if (! (is.character(col) && length(col) == 1 &&
         col %in% c("strand", "seqnames", "score", setdiff(colnames(mcols(gb)), "query"))))
    stop("'col' must be \"strand\", \"seqnames\", \"score\" or the name of a metadata column of 'gb'.")
  type <- match.arg(type)
  if (! (isTRUE(diag) || isFALSE(diag) || inherits(diag, "GBreaks")))
    stop("'diag' must be TRUE, FALSE or a GBreaks object.")
  isNumber <- \(x) is.numeric(x) && length(x) == 1 && ! is.na(x)
  if (! (is.null(resolution) || (isNumber(resolution) && resolution > 0)))
    stop("'resolution' must be NULL or a positive number.")
  if (! (isNumber(minPixels) && minPixels >= 0))
    stop("'minPixels' must be a non-negative number.")
  if (minPixels > 0 && is.null(resolution))
    stop("'minPixels' needs 'resolution', which gives the size of a pixel.")

  # The object as it was given, for the text of the lines.
  original <- gb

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
  data <- data.frame(      start = targetMerged$start,
                             end = targetMerged$end,
                          strand = targetMerged$strand,
                     query.start = ifelse(strand (gb) == "+", queryMerged$start, queryMerged$end),
                       query.end = ifelse(strand (gb) == "+", queryMerged$end,   queryMerged$start),
                        seqnames = seqnames(gb),
                           score = score(gb),
                            text = text)
  if (! col %in% colnames(data)) data[[col]] <- mcols(gb)[[col]]

  if (! is.null(resolution)) {
    # The plot is as long as the sequences of each genome put end to end.
    pixel <- max(sum(as.numeric(seqlengths(gb))),
                 sum(as.numeric(seqlengths(gb$query)))) / resolution
    data  <- simplifyOxfordData(data, gb, original, by = col, pixel = pixel,
                                minPixels = minPixels, points = type == "point")
    if (nrow(data) == 0)
      warning("All the lines are shorter than 'minPixels': the plot is empty.")
  }

  p <- ggplot(data) +
    aes(x = start, y = query.start, xend = end, yend = query.end, text = text)

  if (type == "point")
    p <- p + geom_point(aes(colour = .data[[col]]), shape = 20, size = size)

  if (type == "line")
    p <- p + geom_segment(aes(colour = .data[[col]]),
                          lineend   = "round",
                          linewidth = size)

  ## add title of the plot
  p <- p + ggtitle(paste(sp1Name, "vs", sp2Name, "macrosynteny plot")) +
    theme_bw() +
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
    # them only in fixed-width fonts).  The visible names are single strings:
    # written as a text of its own, " (-)" loses its space in SVG files, where
    # the spaces that start a text are ignored.
    if (any(labels$sp2 %in% flipped))
      labels$sp2 <- lapply(labels$sp2, \(name)
        if (name %in% flipped) paste(name, "(-)")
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

# Simplifies the data of an Oxford plot (see the section "Simplification" of
# ?makeOxfordPlots).
#
# data:      the data of the plot, with one row per alignment of gb;
# gb:        the alignments, with the query sequences reverse-complemented as
#            in the plot;
# original:  the alignments as they were given to makeOxfordPlots();
# by:        the column of the data that gives the colour;
# pixel:     the size of a pixel, in bases;
# minPixels: the lines shorter than this number of pixels are removed;
# points:    the alignments are plotted as points instead of lines.
#
# The rows are in the order in which the last alignment of each line was drawn
# in the complete plot, so that the lines that cross overlap in the same way.

simplifyOxfordData <- function(data, gb, original, by, pixel, minPixels = 0, points = FALSE) {
  colour <- match(data[[by]], unique(data[[by]]))

  if (points) {
    # The point of an alignment is its start.
    key <- paste(colour, floor(data$start / pixel), floor(data$query.start / pixel))
    return(data[! duplicated(key, fromLast = TRUE), ])
  }

  # y - x is the same for all the points of a line of slope 1, and y + x for
  # all the points of a line of slope -1: these numbers identify the diagonals
  # of the plot.  A lane is a set of diagonals that are less than one pixel
  # apart.  An alignment is in a lane when both its ends are.
  slope  <- ifelse(data$query.end < data$query.start, -1, 1)
  lane   <- floor((data$query.start - slope * data$start) / pixel)
  inLane <- lane == floor((data$query.end - slope * data$end) / pixel)

  # The alignments of a lane, between the same sequences and of the same
  # colour, are merged when they are less than one pixel apart on the target
  # genome.  The other alignments stay alone.
  key <- paste(colour, as.integer(seqnames(gb)), as.integer(seqnames(gb$query)), slope, lane)
  key[! inLane] <- paste("alone", which(! inLane))
  lines   <- reduce(GRanges(key, ranges(gb)), with.revmap = TRUE,
                    min.gapwidth = max(1, ceiling(pixel)))
  members <- lines$revmap
  several <- lengths(members) > 1

  # The alignment where each line starts and the one where it ends, which
  # are the same when a line is one alignment.
  member <- function(position)
    unlist(members)[start(PartitioningByEnd(members)) + position - 1L]
  first  <- member(which.min(extractList(start(gb), members)))
  last   <- member(which.max(extractList(end(gb),   members)))

  simplified <- data.frame(
          start = data$start[first],
            end = data$end[last],
         strand = data$strand[first],
    query.start = data$query.start[first],
      query.end = data$query.end[last],
       seqnames = data$seqnames[first],
          score = data$score[first],
           text = data$text[first])
  if (! by %in% colnames(simplified)) simplified[[by]] <- data[[by]][first]

  # Score and text of the lines that replace several alignments: the sum of
  # their scores, unless the score gives the colour, in which case it is the
  # same for all; the ranges that they span in the original object, and their
  # number.
  if (any(several)) {
    if (by != "score")
      simplified$score[several] <-
        sum(extractList(as.numeric(data$score), members[several]))
    span <- function(gr)
      paste0(seqnames(gr)[first[several]], ":",
             min(extractList(start(gr), members[several])), "-",
             max(extractList(end(gr),   members[several])))
    simplified$text[several] <-
      paste0(span(granges(original)), ":", strand(original)[first[several]], "<br>",
             span(original$query), "<br>",
             lengths(members)[several], " alignments")
  }

  long <- pmax(simplified$end - simplified$start,
               abs(simplified$query.end - simplified$query.start)) >= minPixels * pixel
  drawingOrder <- order(max(members))
  simplified   <- simplified[drawingOrder[long[drawingOrder]], ]
  rownames(simplified) <- NULL
  simplified
}
