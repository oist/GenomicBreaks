#' Parallel plot of a pair of sequences, with their inversions
#'
#' Draws one sequence of the _target_ genome and one of the _query_ genome as
#' two parallel bars, with each alignment as a ribbon between them, and
#' optionally the inversions found by [iterateSVs()] or [findSVs()] as arcs.
#'
#' The _target_ sequence is on top and the _query_ sequence below.  A ribbon
#' is crossed when its alignment is reversed.  The query sequence is
#' reverse-complemented when the covariance of the alignment coordinates is
#' negative, as in [makeOxfordPlots()].
#'
#' When `sv` is given, the alignments contained in translocations (see
#' [svTypeOfAlignments()]) are drawn in grey, and each inversion is drawn in
#' its own colour as:
#'
#' * an arc above the target bar between its two breakpoints on the target
#'   genome, and an arc below the query bar between its two breakpoints on
#'   the query genome, at the middle of the breakpoint regions.  The height of
#'   an arc grows with the square root of the width of the inversion, so that
#'   nested inversions give nested arcs, and overlapping inversions crossing
#'   arcs;
#' * two connectors, each joining a breakpoint on the target genome to the
#'   same breakpoint on the query genome, which frame the crossed ribbons of
#'   the inversion;
#' * dots at the breakpoints on both bars, and over the largest arcs a label
#'   with the length of the inversion on the _target_ genome.
#'
#' @param gb A [`GBreaks`] object.
#' @param chrT A sequence of the _target_ genome.  Defaults to the first one.
#' @param chrQ A sequence of the _query_ genome.  Defaults to the one with the
#'        longest total of alignments with `chrT`.
#' @param sv Structural variants of `gb`, such as found by [iterateSVs()].
#' @param window Range of `chrT` to plot (two numbers).  The range of `chrQ`
#'        is then the one of the alignments of the window that are in no
#'        structural variant or in an inversion, without the extreme 1 %.
#' @param arcHeight Height of the arc of the largest inversion, as a fraction
#'        of the distance between the bars.
#' @param palette Colours of the inversions, recycled.
#'
#' @return A `ggplot2` object.
#'
#' @note Experimental: the name, the arguments and the result of this
#' function may change in a minor release of the package, without a change
#' of its major version number.
#'
#' @author Claude Opus 5.5 (Anthropic), prompted by Charles Plessy
#'
#' @examples
#' makeParallelPlot(exampleClownInversion, sv = iterateSVs(exampleClownInversion))
#' makeParallelPlot(exampleInversion)
#'
#' @family plot functions
#' @family Structural variants
#'
#' @export

makeParallelPlot <- function(gb, chrT = NULL, chrQ = NULL, sv = NULL,
                             window = NULL, arcHeight = 0.35, palette = NULL) {
  if (is.null(chrT)) chrT <- seqlevelsInUse(gb)[1]
  if (is.null(chrQ)) {
    onT  <- gb[seqnames(gb) == chrT]
    chrQ <- names(which.max(tapply(width(onT$query), as.character(seqnames(onT$query)), sum)))
  }
  gb <- gb[seqnames(gb) == chrT & seqnames(gb$query) == chrQ]
  if (length(gb) == 0) stop("No alignment between ", chrT, " and ", chrQ, ".")
  if (! is.null(sv)) sv <- sv[seqnames(sv) == chrT & seqnames(sv$query) == chrQ]
  svType <- function(gb) if (is.null(sv)) rep(NA_character_, length(gb)) else svTypeOfAlignments(gb, sv)
  type <- svType(gb)
  inv  <- if (is.null(sv)) sv else sv[sv$type == "Inv"]

  # Window on the target genome, and the matching window on the query genome.
  lengthOf <- function(gr, name) {
    len <- seqlengths(gr)[name]
    if (is.na(len)) max(end(gr)[as.character(seqnames(gr)) == name]) else len
  }
  if (is.null(window)) {
    tw <- c(1, lengthOf(granges(gb), chrT))
    qw <- c(1, lengthOf(gb$query, chrQ))
  } else {
    tw <- window
    gb   <- gb[start(gb) >= tw[1] & end(gb) <= tw[2]]
    type <- svType(gb)
    colinear <- is.na(type) | type == "Inv"
    qw <- stats::quantile(c(start(gb$query)[colinear], end(gb$query)[colinear]),
                          c(0.01, 0.99), names = FALSE)
    inQ <- start(gb$query) >= qw[1] & end(gb$query) <= qw[2]
    gb <- gb[inQ]; type <- type[inQ]
    if (! is.null(inv))
      inv <- inv[start(inv) >= tw[1] & end(inv) <= tw[2] &
                 start(inv$query) >= qw[1] & end(inv$query) <= qw[2]]
  }

  # Orientation of the query: sign of the covariance of the middles.
  ok <- is.na(type)
  if (sum(ok) < 2) ok <- rep(TRUE, length(gb))
  tm <- (start(gb) + end(gb)) / 2
  qm <- (start(gb$query) + end(gb$query)) / 2
  covariance <- if (sum(ok) > 1)
    stats::cov.wt(cbind(tm[ok], qm[ok]), wt = width(gb)[ok] / sum(width(gb)[ok]))$cov[1, 2] else 1
  flip <- ! is.na(covariance) && covariance < 0

  # Both windows are drawn on [0, 1].
  tx <- function(pos) (pos - tw[1]) / diff(tw)
  qx <- function(pos) if (flip) (qw[2] - pos) / diff(qw) else (pos - qw[1]) / diff(qw)
  plus <- as.character(strand(gb)) == "+"
  q1 <- ifelse(plus, start(gb$query), end(gb$query))   # aligned to the target start
  q2 <- ifelse(plus, end(gb$query),   start(gb$query)) # aligned to the target end
  top <- 0.97; bottom <- 0.03
  ribbons <- data.frame(
    id = rep(seq_along(gb), each = 4),
    x  = c(rbind(tx(start(gb)), tx(end(gb)), qx(q2), qx(q1))),
    y  = rep(c(top, top, bottom, bottom), length(gb)),
    kind = rep(ifelse(! is.na(type) & type == "Tra", "translocated",
                      ifelse(plus != flip, "same orientation", "reversed")), each = 4))

  span <- function(v) if (max(tw, qw) >= 1e6) sprintf("%.2f Mb", v / 1e6) else format(round(v), big.mark = ",")
  bar  <- function(y) annotate("rect", xmin = 0, xmax = 1, ymin = y - 0.03, ymax = y + 0.03,
                               fill = "grey85", colour = "grey40", linewidth = 0.2)
  p <- ggplot() + bar(1) + bar(0) +
    geom_polygon(data = ribbons, aes(.data$x, .data$y, group = .data$id, fill = .data$kind),
                 alpha = 0.5, colour = NA) +
    scale_fill_manual(values = c("same orientation" = "#F8766D", reversed = "#00BFC4",
                                 translocated = "grey60"), name = "alignment") +
    annotate("text", x = 0, y = c(1.06, -0.06), hjust = 0, vjust = c(0, 1), size = 3.2,
             label = c(sprintf("%s  %s-%s", chrT, span(tw[1]), span(tw[2])),
                       sprintf("%s%s  %s-%s", chrQ, if (flip) " (-)" else "", span(qw[1]), span(qw[2])))) +
    scale_x_continuous(expand = expansion(0.01)) +
    scale_y_continuous(expand = expansion(0.02)) +
    coord_cartesian(xlim = c(0, 1), clip = "off") +
    theme_void() +
    theme(legend.position = "bottom",
          plot.background = element_rect(fill = "white", colour = NA))
  if (is.null(inv) || length(inv) == 0) return(p)

  # Breakpoints of the inversions: the middle of the regions on each side.
  te <- breakpointEdges(inv$tbreaks, granges(inv))
  qe <- breakpointEdges(inv$qbreaks, inv$query)
  keep <- ! is.na(te$left) & ! is.na(te$right) & ! is.na(qe$left) & ! is.na(qe$right)
  if (! any(keep)) return(p)
  inv <- inv[keep]; te <- lapply(te, `[`, keep); qe <- lapply(qe, `[`, keep)
  # Breakpoint A is before the inversion on the target genome; on the query
  # genome, it is the one before (inversion on -) or after (on +) it.
  minus <- as.character(strand(inv)) == "-"
  tA <- te$left; tB <- te$right
  qA <- ifelse(minus, qe$left, qe$right); qB <- ifelse(minus, qe$right, qe$left)
  n  <- length(inv)
  if (is.null(palette)) palette <- grDevices::hcl.colors(max(n, 2), "Dark 3")
  colours <- rep_len(palette, n)
  size <- ifelse(width(inv) >= 1e4, sprintf("%.0f kb", width(inv) / 1e3),
          ifelse(width(inv) >= 1e3, sprintf("%.1f kb", width(inv) / 1e3),
                 sprintf("%d bp", width(inv))))
  label <- size
  key   <- factor(seq_len(n))
  iteration <- if (is.null(inv$iteration)) rep(1L, n) else inv$iteration

  arc <- function(x1, x2, base, height, direction) {
    t <- seq(0, pi, length.out = 50)
    data.frame(x = (x1 + x2) / 2 + (x2 - x1) / 2 * cos(t),
               y = base + direction * height * sin(t))
  }
  h <- arcHeight * sqrt(width(inv) / max(width(inv)))
  arcs <- function(from, to, base, direction)
    do.call(rbind, lapply(seq_len(n), \(i) cbind(arc(from[i], to[i], base, h[i], direction),
                                                inv = key[i], iteration = iteration[i])))
  arcsT <- arcs(tx(tA), tx(tB), 1, 1)
  arcsQ <- arcs(qx(qA), qx(qB), 0, -1)
  connectors <- data.frame(inv = rep(key, 2), iteration = rep(iteration, 2),
                           x = c(tx(tA), tx(tB)), xend = c(qx(qA), qx(qB)),
                           y = top, yend = bottom)
  dots <- data.frame(inv = rep(key, 4), x = c(tx(tA), tx(tB), qx(qA), qx(qB)),
                     y = rep(c(1, 1, 0, 0), each = n))
  labels <- data.frame(inv = key, x = (tx(tA) + tx(tB)) / 2, y = 1 + h + 0.03, label = label)
  labels <- labels[h > 0.12 * arcHeight, ]
  path <- function(d) geom_path(data = d, linewidth = 0.6,
                                aes(.data$x, .data$y, group = .data$inv, colour = .data$inv,
                                    linetype = factor(.data$iteration)))
  p +
    geom_segment(data = connectors, linewidth = 0.5,
                 aes(.data$x, .data$y, xend = .data$xend, yend = .data$yend,
                     colour = .data$inv, linetype = factor(.data$iteration))) +
    path(arcsT) + path(arcsQ) +
    geom_point(data = dots, aes(.data$x, .data$y, colour = .data$inv), size = 1.6) +
    geom_text(data = labels, size = 2.6, vjust = 0,
              aes(.data$x, .data$y, label = .data$label, colour = .data$inv)) +
    # Room for the text of the labels, which the limits of the plot ignore.
    geom_blank(data = labels, aes(.data$x, .data$y + 0.07)) +
    scale_colour_manual(values = stats::setNames(colours, levels(key)), guide = "none") +
    scale_linetype_discrete(name = "iteration")
}
