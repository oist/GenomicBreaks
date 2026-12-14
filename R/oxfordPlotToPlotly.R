#' Interactive Oxford plots
#'
#' Converts an Oxford plot made by [`makeOxfordPlots()`] to an interactive plot
#' of the \pkg{plotly} package, in which one can zoom and pan, and read the
#' coordinates of an alignment by pointing at it.
#'
#' The conversion is done by [`plotly::ggplotly()`].  Alone, it loses the names
#' of the sequences and the lines between them, because it translates neither
#' the secondary axes of a plot nor the axis breaks that have no label.  This
#' function restores both.  The names are written at the middle of each
#' sequence, followed by `(-)` for the _query_ sequences that the plot
#' reverse-complemented.  The lines are drawn in the colour and width of the
#' grid lines of the plot, or not drawn when its theme has no grid.  An axis
#' whose scale was replaced, for instance with `scale_x_continuous()` to show
#' coordinates, is left as `ggplotly()` made it.
#'
#' When zooming in, the names of the sequences go out of view.  Therefore, by
#' default (`coordinates = TRUE`), once fewer than two of them are in view the
#' axes show positions instead, such as `chr1 12.5 Mb`, at round values of the
#' coordinates of the object from which the plot was made.  On a
#' reverse-complemented _query_ sequence they are followed by `(-)`, and
#' decrease along the axis.  The names come back when zooming out.  These
#' positions are computed by the web browser each time the view changes, with
#' JavaScript added to the plot by [`htmlwidgets::onRender()`]; they are not
#' shown in static exports of the plot made without a web browser.
#'
#' The text displayed when the pointer is on an alignment gives its coordinates
#' in the object from which the plot was made: the _target_ range with its
#' strand, then the _query_ range.  These are not the coordinates of the plot,
#' in which the sequences are concatenated.  In particular, an alignment on a
#' reverse-complemented _query_ sequence is drawn and coloured as on the strand
#' opposite to the one of its text.
#'
#' @section Limits:
#'
#' * The name of a sequence is displayed only while the middle of the sequence
#'   is in view.  With `coordinates = FALSE`, after zooming in further, point
#'   at an alignment to know where the view is.
#' * The text of an alignment is displayed when the pointer is near one of its
#'   two ends (20 pixels by default), and not along its line.
#' * With WebGL (`webgl = TRUE`), a web page can display only a few plots (4 to
#'   8 according to the documentation of plotly), because web browsers limit
#'   the number of WebGL contexts per page.  In a document with more plots,
#'   use `webgl = FALSE`.
#' * Without WebGL (`webgl = FALSE`), the alignments shorter than about one
#'   pixel are not drawn: at the scale of whole genomes the plot can be empty
#'   until one zooms in, and each redraw takes longer.
#' * Plots coloured by score (`col = "score"` in `makeOxfordPlots()`) are
#'   converted to one set of lines per distinct score, which takes a long time
#'   beyond a few thousand alignments.  Colour large objects by `strand` or by
#'   `seqnames`.
#'
#' @param p A plot made by `makeOxfordPlots()`.
#' @param webgl Draw the alignments with WebGL (`TRUE`, the default) or as
#'        vector graphics (SVG, `FALSE`).  See the limits of each below.
#' @param tooltip The aesthetics to display when the pointer is on an
#'        alignment, passed to `ggplotly()`.  The default, `text`, is the
#'        coordinates of the alignment.  `c("text", "colour")` adds the
#'        variable that gives the colour, and `all` also adds the coordinates
#'        in the plot.
#' @param coordinates Show positions on the axes when zooming in shows the
#'        names of fewer than two sequences (`TRUE`, the default, if the
#'        \pkg{htmlwidgets} package is installed), or only the names (`FALSE`).
#' @param ... Other arguments passed to `ggplotly()`, such as `width` and
#'        `height`.
#'
#' @return A `plotly` object, which is displayed when printed, and can be
#' further modified with the functions of the \pkg{plotly} package, for
#' instance `plotly::layout()`, or saved in an HTML file with
#' `htmlwidgets::saveWidget()`.
#'
#' @author Claude Fable 5.2 (Anthropic), prompted by Charles Plessy
#'
#' @family plot functions
#'
#' @examplesIf requireNamespace("plotly", quietly = TRUE)
#' # chrQ2 is reverse-complemented in the plot: the text of its alignments
#' # gives their coordinates in the original orientation.
#' gb <- permutationVectorToGBreaks(c(1, 2, 3, -8, 5, 6, 7, -4), qsplit = c(3, 5))
#' makeOxfordPlots(gb) |> oxfordPlotToPlotly()
#'
#' # The plot can be modified before the conversion, and drawn without WebGL.
#' p <- makeOxfordPlots(exampleTranslocation, col = "seqnames") + ggplot2::theme_bw()
#' oxfordPlotToPlotly(p, webgl = FALSE)
#'
#' @export

oxfordPlotToPlotly <- function(p, webgl = TRUE, tooltip = "text",
                               coordinates = TRUE, ...) {

  if (! requireNamespace("plotly", quietly = TRUE))
    stop("The 'plotly' package is needed to make interactive plots.")
  if (! inherits(p, "ggplot"))
    stop("'p' must be a plot made by makeOxfordPlots().")

  # A plot that has no text to display shows what ggplotly() shows by default.
  if (missing(tooltip) && ! "text" %in% names(p$mapping)) tooltip <- "all"

  if (! (isTRUE(coordinates) || isFALSE(coordinates)))
    stop("'coordinates' must be TRUE or FALSE.")
  if (isTRUE(coordinates) && ! requireNamespace("htmlwidgets", quietly = TRUE))
    coordinates <- FALSE

  pl <- plotly::ggplotly(p, tooltip = tooltip, ...)
  axes <- list()

  for (aesthetic in c("x", "y")) {
    scale    <- p$scales$get_scales(aesthetic)
    axisName <- paste0(aesthetic, "axis")
    axis     <- pl$x$layout[[axisName]]
    if (is.null(scale) || is.null(axis)) next

    # The lines between the sequences are the breaks of the primary axis.
    # ggplotly() drops them because they have no label.  They are added with
    # the look of the grid, as shapes rather than as minor grid lines, which
    # need plotly 4.12.0 or later.
    bounds <- scale$breaks
    if (is.numeric(bounds) && is.null(scale$labels) && isTRUE(axis$showgrid)) {
      line   <- list(color = axis$gridcolor, width = axis$gridwidth)
      shapes <- lapply(bounds, function(bound) {
        if (aesthetic == "x")
          list(type = "line", layer = "below", line = line,
               xref = "x",     x0 = bound, x1 = bound,
               yref = "paper", y0 = 0,     y1 = 1)
        else
          list(type = "line", layer = "below", line = line,
               xref = "paper", x0 = 0,     x1 = 1,
               yref = "y",     y0 = bound, y1 = bound)
      })
      pl$x$layout$shapes <- c(pl$x$layout$shapes, shapes)
    }

    # The names of the sequences are the labels of the secondary axis, which
    # ggplotly() does not translate.  They become the labels of the axis, and
    # the grid is turned off so that no line is drawn through them.
    secondary <- scale$secondary.axis
    if (inherits(secondary, "AxisSecondary") && is.numeric(secondary$breaks) &&
        (is.character(secondary$labels) || is.expression(secondary$labels)) &&
        length(secondary$labels) == length(secondary$breaks)) {
      axis$tickmode <- "array"
      axis$tickvals <- I(secondary$breaks)
      axis$ticktext <- I(plotmathToText(secondary$labels))
      axis$showgrid <- FALSE
      # Let plotly rotate the names that would overlap.
      if (aesthetic == "x" && isTRUE(axis$tickangle == 0))
        axis$tickangle <- "auto"
      # The data needed to label the axis with coordinates when zooming in:
      # the ends of the sequences in the plot (the breaks of the primary axis)
      # and, for each sequence, its name and whether it is reverse-complemented.
      sequences <- sequencesOnAxis(secondary$labels)
      if (isTRUE(coordinates) && is.numeric(bounds) &&
          length(bounds) == length(sequences$name) + 1) {
        axis$automargin <- TRUE
        axes[[axisName]] <- list(bounds  = I(bounds),
                                 name    = I(sequences$name),
                                 flipped = I(sequences$flipped),
                                 mids    = I(secondary$breaks),
                                 text    = I(axis$ticktext))
      }
      pl$x$layout[[axisName]] <- axis
    }
  }

  if (length(axes) > 0)
    pl <- htmlwidgets::onRender(pl, coordinateTicksJS, data = axes)

  # Lines and points are traces of type 'scatter', whose WebGL equivalent is
  # 'scattergl'.  It has no 'hoveron' attribute: leaving the one that
  # ggplotly() sets would give a warning each time the plot is displayed.
  # plotly::toWebGL() is not used because it warns on plots without layer.
  if (isTRUE(webgl))
    pl$x$data <- lapply(pl$x$data, function(trace) {
      if (identical(trace$type, "scatter")) {
        trace$type    <- "scattergl"
        trace$hoveron <- NULL
      }
      trace
    })

  pl
}

# Converts axis labels to the text markup of plotly.  The labels are character
# strings, or plotmath expressions when makeOxfordPlots() follows some names
# with " (-)": phantom() then reserves the room of that text after the other
# names, without drawing it, so that all names are aligned.  A hidden <span>
# does the same in plotly.

plotmathToText <- function(x) {
  if (is.character(x))  return(x)
  if (is.expression(x)) return(vapply(x, plotmathToText, character(1)))
  if (is.call(x) && is.name(x[[1]])) {
    args <- vapply(as.list(x)[-1], plotmathToText, character(1)) |>
      paste(collapse = "")
    fun  <- as.character(x[[1]])
    if (fun == "paste")   return(args)
    if (fun == "phantom") return(paste0('<span style="visibility:hidden">',
                                        args, "</span>"))
  }
  paste(deparse(x), collapse = "")
}

# Names of the sequences of an axis, and whether each is reverse-complemented,
# from the labels that makeOxfordPlots() gives to its secondary axis: a
# character vector of names, or an expression in which the name of each
# reverse-complemented sequence is a string ending in " (-)", and the other
# names are calls to paste(name, phantom(" (-)")).

sequencesOnAxis <- function(labels) {
  if (is.character(labels))
    return(list(name = labels, flipped = rep(FALSE, length(labels))))
  name    <- character(0)
  flipped <- logical(0)
  for (label in as.list(labels)) {
    if (is.character(label)) {
      name    <- c(name, sub(" \\(-\\)$", "", label))
      flipped <- c(flipped, grepl(" \\(-\\)$", label))
    } else if (is.call(label) && length(label) > 1) {
      name    <- c(name, plotmathToText(label[[2]]))
      flipped <- c(flipped, FALSE)
    } else {
      name    <- c(name, plotmathToText(label))
      flipped <- c(flipped, FALSE)
    }
  }
  list(name = name, flipped = flipped)
}

# JavaScript run by the web browser after it draws an interactive plot, and
# each time the view changes.  `axes` has, for each axis that shows sequence
# names, the ends of the sequences in the coordinates of the plot (`bounds`),
# their names, whether they are reverse-complemented (`flipped`), and the
# position and text of the names (`mids`, `text`).
#
# While the middles of two sequences or more are in view, the axis shows the
# names, as made by oxfordPlotToPlotly().  Otherwise, it shows about four
# positions, at round values of the coordinates of the input object
# ("chr1 12.5 Mb"), with " (-)" after the name of a reverse-complemented
# sequence, whose coordinates then decrease along the axis.  In the plot, a
# base at position u of a sequence (counted from 1 in the orientation of the
# plot) is at its start in the plot plus u, and a reverse-complemented
# sequence of length L has the base of position k of the input at u = L - k + 1.

coordinateTicksJS <- r"(
function(el, x, axes) {
  function niceStep(span) {
    var raw = span / 4;
    var magnitude = Math.pow(10, Math.floor(Math.log10(raw)));
    var f = raw / magnitude;
    var step = (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * magnitude;
    return Math.max(1, step);
  }
  function position(k, step) {
    if (step >= 1000) {
      var digits = Math.max(0, Math.ceil(-Math.log10(step / 1e6) - 1e-9));
      return (k / 1e6).toFixed(digits) + ' Mb';
    }
    return Math.round(k).toLocaleString('en-US');
  }
  function ticks(axis, range) {
    var a = Math.min(range[0], range[1]), b = Math.max(range[0], range[1]);
    var n = axis.name.length, names = 0, i;
    for (i = 0; i < n; i++)
      if (axis.mids[i] >= a && axis.mids[i] <= b) names++;
    if (names >= 2) return {vals: axis.mids, text: axis.text};
    var step = niceStep(b - a), found = [];
    for (i = 0; i < n; i++) {
      var start = axis.bounds[i], len = axis.bounds[i + 1] - start;
      var lo = Math.max(a, start), hi = Math.min(b, start + len);
      if (lo > hi) continue;
      var flipped = axis.flipped[i];
      var o1 = flipped ? len - (lo - start) + 1 : lo - start;
      var o2 = flipped ? len - (hi - start) + 1 : hi - start;
      var kmax = Math.max(o1, o2);
      for (var k = Math.ceil(Math.min(o1, o2) / step) * step; k <= kmax; k += step) {
        var u = flipped ? len - k + 1 : k;
        found.push([start + u, axis.name[i] + ' ' + position(k, step) + (flipped ? ' (-)' : '')]);
      }
    }
    found.sort(function(p, q) { return p[0] - q[0]; });
    var vals = [], text = [];
    for (i = 0; i < found.length; i++) {
      if (vals.length > 0 && found[i][0] - vals[vals.length - 1] < step / 2) continue;
      vals.push(found[i][0]);
      text.push(found[i][1]);
    }
    return {vals: vals, text: text};
  }
  var updating = false;
  function update() {
    var layout = el._fullLayout, change = {}, changed = false;
    ['xaxis', 'yaxis'].forEach(function(name) {
      if (!axes[name] || !layout[name]) return;
      var t = ticks(axes[name], layout[name].range);
      var now = layout[name].ticktext || [];
      if (now.length === t.text.length && now.every(function(s, j) { return s === t.text[j]; })) return;
      change[name + '.tickvals'] = t.vals;
      change[name + '.ticktext'] = t.text;
      changed = true;
    });
    if (!changed) return;
    updating = true;
    Plotly.relayout(el, change).then(
      function() { updating = false; },
      function() { updating = false; });
  }
  el.on('plotly_relayout', function(event) {
    if (updating) return;
    var keys = Object.keys(event || {});
    if (keys.some(function(key) { return /range|autorange/.test(key); })) update();
  });
  update();
}
)"
