#' Highlight regions in an Oxford plot
#'
#' Adds rectangles to a plot made by [makeOxfordPlots()], behind its
#' alignments, for instance to show where the inversions found by
#' [iterateSVs()] are.
#'
#' @param p A plot made by [makeOxfordPlots()].
#' @param regions A [`GBreaks`] object, such as the structural variants of
#'        [iterateSVs()]: each range becomes a rectangle spanning its _target_
#'        and its _query_ coordinates.  Or a `GRanges` object of _target_
#'        coordinates, which become bands across the whole plot.
#' @param resolution,minPixels Size of the smallest rectangle drawn: a
#'        rectangle whose sides are both shorter than `minPixels` pixels, a
#'        pixel being the length of the longest axis divided by `resolution`,
#'        is dropped (`small = "drop"`) or drawn with this size
#'        (`small = "enlarge"`), around its centre.
#' @param small What to do with the rectangles smaller than `minPixels`.
#' @param fill Column of `regions` giving the colour of the rectangles (such as
#'        `"type"`), or a colour.
#' @param alpha Opacity of the rectangles.
#'
#' @return The plot with one more layer, under the others.  The data of the
#' new layer has a column `text`, which [oxfordPlotToPlotly()] displays when
#' pointing at a rectangle.
#'
#' @author Claude Opus 5.5 (Anthropic), prompted by Charles Plessy
#'
#' @examples
#' p <- makeOxfordPlots(exampleInversion)
#' highlightRegions(p, iterateSVs(exampleInversion))
#'
#' @importFrom ggplot2 geom_rect aes
#' @export

highlightRegions <- function(p, regions, resolution = 1000, minPixels = 1,
                             small = c("drop", "enlarge"), fill = "type",
                             alpha = 0.25, colour = "grey30", linewidth = 0.2,
                             above = FALSE) {
  small <- match.arg(small)
  x <- axisSequences(p, "x")
  y <- axisSequences(p, "y")
  if (is.null(x) || is.null(y))
    stop("'p' must be a plot made by makeOxfordPlots() with sequence names on both axes.")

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
  rect$text <- paste0(
    if (! is.null(regions$name)) paste0(regions$name, "<br>") else "",
    as.character(granges(regions)),
    if (isGB) paste0("<br>", as.character(regions$query)) else "")
  if (fill %in% colnames(mcols(regions))) {
    rect$fill <- as.character(mcols(regions)[[fill]])
  } else {
    rect$fill <- fill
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
  layer <- suppressWarnings(if (fill %in% colnames(mcols(regions))) {
    geom_rect(data = rect, inherit.aes = FALSE, alpha = alpha,
              colour = colour, linewidth = linewidth,
              aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin,
                  ymax = .data$ymax, fill = .data$fill, text = .data$text))
  } else {
    geom_rect(data = rect, inherit.aes = FALSE, alpha = alpha, fill = fill,
              colour = colour, linewidth = linewidth,
              aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin,
                  ymax = .data$ymax, text = .data$text))
  })
  p <- p + layer
  # Draw the rectangles under the alignments.
  if (! above) {
    n <- length(p$layers)
    p$layers <- p$layers[c(n, seq_len(n - 1))]
  }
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
