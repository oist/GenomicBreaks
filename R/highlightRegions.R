#' Highlight regions in an Oxford plot
#'
#' Adds rectangles to a plot made by [makeOxfordPlots()], for instance around
#' the inversions found by [iterateSVs()], and dots at their breakpoints.
#'
#' Each rectangle spans the _target_ and the _query_ range of a region.  The
#' rectangles have no background by default, so that nested or overlapping
#' inversions stay visible.
#'
#' When `regions` has the `tbreaks` and `qbreaks` columns of [findSVs()] and
#' [iterateSVs()], a dot is drawn at each breakpoint of each inversion, in the
#' middle of its breakpoint regions on the two genomes.  The dots are at the
#' two corners of the rectangle that lie on the diagonal of the flanks:
#' bottom-left and top-right when the inversion is on the `-` strand (its
#' flanks on the `+` strand), top-left and bottom-right otherwise.  When an
#' inversion has three breakpoint regions on a genome (some triple
#' inversions), only the first and the last one are used.  Unlike the
#' rectangles, the dots keep the same size whatever the scale of the plot, so
#' that inversions too small to be seen as rectangles are still shown.
#'
#' @param p A plot made by [makeOxfordPlots()].
#' @param regions A [`GBreaks`] object, such as the inversions found by
#'        [iterateSVs()]: each range becomes a rectangle spanning its _target_
#'        and its _query_ coordinates.  Or a `GRanges` object of _target_
#'        coordinates, which become bands across the whole plot.
#' @param resolution,minPixels Size of the smallest rectangle drawn: a
#'        rectangle whose sides are both shorter than `minPixels` pixels, a
#'        pixel being the length of the longest axis divided by `resolution`,
#'        is dropped (`small = "drop"`, its breakpoints being still drawn) or
#'        drawn with this size around its centre (`small = "enlarge"`).
#' @param small What to do with the rectangles smaller than `minPixels`.
#' @param fill Colour of the inside of the rectangles (none by default), or
#'        a column of `regions` that gives it, such as `"type"`.
#' @param alpha Opacity of the inside of the rectangles.
#' @param colour,linewidth Colour and width of the outline of the
#'        rectangles; the colour is also the colour of the dots.
#' @param linetype Type of the outline, or a column of `regions` that gives
#'        it, such as `"iteration"`, to tell apart the inversions found at
#'        each iteration of [iterateSVs()].
#' @param breakpoints Draw the breakpoints of the inversions as dots.
#' @param pointSize Size of the dots.
#' @param above Draw the rectangles over the alignments (default) or under
#'        them.  The dots are always drawn over them.
#'
#' @return The plot with one or two more layers.  Their data have a column
#' `text`, which [oxfordPlotToPlotly()] displays when pointing at a corner of
#' a rectangle or at a dot.
#'
#' @author Claude Opus 5.5 (Anthropic), prompted by Charles Plessy
#'
#' @examples
#' sv <- iterateSVs(exampleClownInversion)
#' makeOxfordPlots(exampleClownInversion) |> highlightRegions(sv)
#' makeOxfordPlots(exampleClownInversion) |>
#'   highlightRegions(sv, linetype = "iteration")
#'
#' @importFrom ggplot2 geom_rect geom_point aes
#' @export

highlightRegions <- function(p, regions, resolution = 1000, minPixels = 1,
                             small = c("drop", "enlarge"), fill = NA,
                             alpha = 0.25, colour = "darkorange3",
                             linewidth = 0.4, linetype = "solid",
                             breakpoints = TRUE, pointSize = 1.5,
                             above = TRUE) {
  small <- match.arg(small)
  x <- axisSequences(p, "x")
  y <- axisSequences(p, "y")
  if (is.null(x) || is.null(y))
    stop("'p' must be a plot made by makeOxfordPlots() with sequence names on both axes.")
  isColumn <- function(arg) is.character(arg) && length(arg) == 1 &&
    arg %in% colnames(mcols(regions))

  toPlot <- function(axis, seqnames, pos) {
    i <- match(as.character(seqnames), axis$name)
    u <- ifelse(axis$flipped[i], axis$length[i] - pos + 1, pos)
    axis$start[i] + u
  }
  isGB <- inherits(regions, "GBreaks") || ! is.null(regions$query)
  rect <- data.frame(
    xmin = toPlot(x, seqnames(regions), start(regions)),
    xmax = toPlot(x, seqnames(regions), end(regions)))
  if (isGB) {
    y1 <- toPlot(y, seqnames(regions$query), start(regions$query))
    y2 <- toPlot(y, seqnames(regions$query), end(regions$query))
    rect$ymin <- pmin(y1, y2)
    rect$ymax <- pmax(y1, y2)
  } else {
    rect$ymin <- -Inf
    rect$ymax <-  Inf
  }
  label <- if (! is.null(regions$name)) paste0(regions$name, "<br>") else ""
  rect$text <- paste0(label, as.character(granges(regions)),
    if (isGB) paste0("<br>", as.character(regions$query)) else "")
  rect$fill     <- if (isColumn(fill))     as.character(mcols(regions)[[fill]])     else fill
  rect$linetype <- if (isColumn(linetype)) as.character(mcols(regions)[[linetype]]) else linetype

  # Breakpoints, before the small rectangles are dropped.
  dots <- NULL
  if (isTRUE(breakpoints) && isGB && ! is.null(regions$tbreaks) && ! is.null(regions$qbreaks)) {
    keep <- lengths(regions$tbreaks) > 0 & lengths(regions$qbreaks) > 0
    if (! is.null(regions$type)) keep <- keep & regions$type == "Inv"
    if (any(keep)) {
      ends <- function(grl, which) {
        part <- PartitioningByEnd(grl)
        unlist(grl)[if (which == "first") start(part) else end(part)]
      }
      middle <- function(gr) (start(gr) + end(gr)) / 2
      tb <- regions$tbreaks[keep]; qb <- regions$qbreaks[keep]
      t1 <- ends(tb, "first"); t2 <- ends(tb, "last")
      q1 <- ends(qb, "first"); q2 <- ends(qb, "last")
      # An inversion on the - strand has its flanks on the + strand: its
      # first breakpoint on the target genome is also its first on the query
      # genome.  On the + strand, it is the last one.
      minus <- as.character(strand(regions))[keep] == "-"
      qa <- ifelse(minus, middle(q1), middle(q2))
      qz <- ifelse(minus, middle(q2), middle(q1))
      qaName <- ifelse(minus, as.character(q1), as.character(q2))
      qzName <- ifelse(minus, as.character(q2), as.character(q1))
      dots <- data.frame(
        x = c(toPlot(x, seqnames(t1), middle(t1)), toPlot(x, seqnames(t2), middle(t2))),
        y = c(toPlot(y, seqnames(q1), qa),         toPlot(y, seqnames(q2), qz)),
        text = paste0(rep(label[keep], 2), "breakpoint<br>",
                      c(as.character(t1), as.character(t2)), "<br>",
                      c(qaName, qzName)))
      dots <- dots[! is.na(dots$x) & ! is.na(dots$y), ]
    }
  }

  # Rectangles out of the plot (sequences not shown) are dropped.
  rect <- rect[! is.na(rect$xmin) & ! is.na(rect$ymin), ]

  # Size cutoff
  pixel <- max(sum(x$length), sum(y$length)) / resolution
  side  <- pmax(rect$xmax - rect$xmin, ifelse(is.finite(rect$ymax), rect$ymax - rect$ymin, 0))
  tooSmall <- side < minPixels * pixel
  if (small == "drop") {
    rect <- rect[! tooSmall, ]
  } else {
    grow <- function(lo, hi) {
      mid  <- (lo + hi) / 2
      half <- pmax(hi - lo, minPixels * pixel) / 2
      list(mid - half, mid + half)
    }
    g <- grow(rect$xmin, rect$xmax); rect$xmin <- g[[1]]; rect$xmax <- g[[2]]
    if (isGB) { g <- grow(rect$ymin, rect$ymax); rect$ymin <- g[[1]]; rect$ymax <- g[[2]] }
  }

  # 'text' is an aesthetic for plotly only, hence the warnings suppressed.
  aesthetics <- alist(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin,
                      ymax = .data$ymax, text = .data$text)
  constant <- list(colour = colour, linewidth = linewidth, alpha = alpha)
  if (isColumn(fill)) aesthetics$fill <- quote(.data$fill) else constant$fill <- fill
  if (isColumn(linetype)) aesthetics$linetype <- quote(.data$linetype) else constant$linetype <- linetype
  mapping <- do.call(aes, aesthetics)
  rectLayer <- suppressWarnings(do.call(geom_rect,
    c(list(mapping = mapping, data = rect, inherit.aes = FALSE), constant)))
  n <- length(p$layers)
  p <- p + rectLayer
  if (! above) p$layers <- p$layers[c(n + 1, seq_len(n))]
  if (! is.null(dots) && nrow(dots) > 0)
    p <- p + suppressWarnings(
      geom_point(data = dots, inherit.aes = FALSE, shape = 21, size = pointSize,
                 fill = colour, colour = "white", stroke = 0.3,
                 aes(x = .data$x, y = .data$y, text = .data$text)))
  if (isColumn(linetype)) p <- p + ggplot2::labs(linetype = linetype)
  p
}

# The sequences of an axis of an Oxford plot: name, start in the plot (the
# coordinate of the plot of the base before the first one), length, and
# whether the sequence is reverse-complemented.  NULL when the axis does not
# show sequence names.

axisSequences <- function(p, aesthetic) {
  scale <- p$scales$get_scales(aesthetic)
  if (is.null(scale)) return(NULL)
  bounds    <- scale$breaks
  secondary <- scale$secondary.axis
  if (! inherits(secondary, "AxisSecondary") || ! is.numeric(bounds)) return(NULL)
  sequences <- sequencesOnAxis(secondary$labels)
  if (length(bounds) != length(sequences$name) + 1) return(NULL)
  data.frame(name    = sequences$name,
             start   = head(bounds, -1),
             length  = diff(bounds),
             flipped = sequences$flipped)
}

#' Type of the structural variant containing each alignment
#'
#' @param gb A [`GBreaks`] object.
#' @param sv Structural variants of `gb`, such as found by [iterateSVs()].
#'
#' @return A character vector, parallel to `gb`, with the type of the
#' narrowest structural variant whose _target_ and _query_ ranges both
#' contain the alignment, or `NA`.
#'
#' @author Claude Opus 5.5 (Anthropic), prompted by Charles Plessy
#' @export

svTypeOfAlignments <- function(gb, sv) {
  type <- rep(NA_character_, length(gb))
  if (length(sv) == 0) return(type)
  ht <- findOverlaps(granges(gb), granges(sv), type = "within", ignore.strand = TRUE)
  hq <- findOverlaps(gb$query, sv$query, type = "within", ignore.strand = TRUE)
  both <- intersect(paste(queryHits(ht), subjectHits(ht)), paste(queryHits(hq), subjectHits(hq)))
  if (length(both) == 0) return(type)
  pairs <- do.call(rbind, strsplit(both, " ")) |> apply(2, as.integer) |> matrix(ncol = 2)
  # The narrowest structural variant wins.
  pairs <- pairs[order(pairs[, 1], width(sv)[pairs[, 2]]), , drop = FALSE]
  pairs <- pairs[! duplicated(pairs[, 1]), , drop = FALSE]
  type[pairs[, 1]] <- as.character(sv$type[pairs[, 2]])
  type
}
