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
#' [iterateSVs()], the rectangles go to the middle of the breakpoint regions
#' on each side of the range (where a range has none on one side, to the end
#' of the range), and a dot is drawn at each breakpoint of each inversion,
#' on a corner of its rectangle: bottom-left and top-right when the inversion
#' is on the `-` strand (its flanks on the `+` strand), top-left and
#' bottom-right otherwise.  These are the corners on the diagonal of the
#' flanks, where their lines stop.  When an inversion has three breakpoint
#' regions on a genome (some triple inversions), the middle one, which is
#' inside the range, is not used.  Unlike the rectangles, the dots keep the
#' same size whatever the scale of the plot, so that inversions too small to
#' be seen as rectangles are still shown.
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
  # Edges of the rectangles, in genome coordinates: the ends of the ranges,
  # or the middles of their breakpoint regions when they have some.
  tlo <- start(regions); thi <- end(regions)
  isGB <- inherits(regions, "GBreaks") || ! is.null(regions$query)
  if (isGB) { qlo <- start(regions$query); qhi <- end(regions$query) }
  hasBreaks <- isGB && ! is.null(regions$tbreaks) && ! is.null(regions$qbreaks)
  if (hasBreaks) {
    te <- breakpointEdges(regions$tbreaks, granges(regions))
    qe <- breakpointEdges(regions$qbreaks, regions$query)
    tlo <- ifelse(is.na(te$left),  tlo, te$left)
    thi <- ifelse(is.na(te$right), thi, te$right)
    qlo <- ifelse(is.na(qe$left),  qlo, qe$left)
    qhi <- ifelse(is.na(qe$right), qhi, qe$right)
  }
  rect <- data.frame(
    xmin = toPlot(x, seqnames(regions), tlo),
    xmax = toPlot(x, seqnames(regions), thi))
  if (isGB) {
    y1 <- toPlot(y, seqnames(regions$query), qlo)
    y2 <- toPlot(y, seqnames(regions$query), qhi)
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

  # Breakpoints, at two corners of the rectangles, before the small
  # rectangles are dropped.  An inversion on the - strand has its flanks on
  # the + strand: its breakpoint before it on the target genome is also
  # before it on the query genome, hence the bottom-left and top-right
  # corners.  On the + strand, the top-left and bottom-right ones.
  dots <- NULL
  if (isTRUE(breakpoints) && hasBreaks) {
    inv   <- if (is.null(regions$type)) rep(TRUE, length(regions)) else regions$type == "Inv"
    minus <- as.character(strand(regions)) == "-"
    corner <- function(tside, qside, use) {
      tpos <- te[[tside]]; qpos <- qe[[qside]]
      ok <- use & ! is.na(tpos) & ! is.na(qpos)
      data.frame(
        x = toPlot(x, seqnames(regions), tpos)[ok],
        y = toPlot(y, seqnames(regions$query), qpos)[ok],
        text = paste0(rep_len(label, length(regions)), "breakpoint<br>",
                      te[[paste0(tside, "Name")]], "<br>",
                      qe[[paste0(qside, "Name")]])[ok])
    }
    dots <- rbind(corner("left",  "left",  inv &   minus),
                  corner("right", "right", inv &   minus),
                  corner("left",  "right", inv & ! minus),
                  corner("right", "left",  inv & ! minus))
    dots <- dots[! is.na(dots$x) & ! is.na(dots$y), ]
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

# Middles of the breakpoint regions that delimit each range: for each element
# of `breaks` (a GRangesList parallel to `ranges`), the middle of its last
# region before the range and of its first region after it, on the same
# sequence, with these regions as text; NA when there is none.  A region of
# width zero (two adjacent ranges) has its middle between two bases.

breakpointEdges <- function(breaks, ranges) {
  n    <- length(breaks)
  flat <- unlist(breaks, use.names = FALSE)
  idx  <- rep(seq_len(n), lengths(breaks))
  mid  <- (start(flat) + end(flat)) / 2
  same <- as.character(seqnames(flat)) == as.character(seqnames(ranges))[idx]
  pick <- function(selected, decreasing) {
    i <- which(selected & same)
    i <- i[order(idx[i], if (decreasing) -mid[i] else mid[i])]
    i <- i[! duplicated(idx[i])]
    out <- rep(NA_integer_, n)
    out[idx[i]] <- i
    out
  }
  left  <- pick(mid < start(ranges)[idx], decreasing = TRUE)
  right <- pick(mid > end(ranges)[idx],   decreasing = FALSE)
  list(left = mid[left], right = mid[right],
       leftName  = as.character(flat)[left],
       rightName = as.character(flat)[right])
}
