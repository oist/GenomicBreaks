test_that("oxfordPlotToPlotly restores the names of the sequences and the lines between them", {
  skip_if_not_installed("plotly")
  # One target sequence of 900 bases, and two query sequences of 400 and 600
  # bases, of which chrQ2 is reverse-complemented in the plot.
  gb <- permutationVectorToGBreaks(c(1, 2, 3, -8, 5, 6, 7, -4), qsplit = c(3, 5))
  pl <- makeOxfordPlots(gb) |> oxfordPlotToPlotly()
  expect_s3_class(pl, "plotly")
  layout <- pl$x$layout
  # The names are at the middle of the sequences.
  expect_equal(as.numeric(layout$xaxis$tickvals), 450)
  expect_equal(as.numeric(layout$yaxis$tickvals), c(200, 700))
  expect_identical(as.character(layout$xaxis$ticktext), "chrT1")
  # The invisible text after chrQ1 keeps the names aligned.
  expect_identical(as.character(layout$yaxis$ticktext),
                   c('chrQ1<span style="visibility:hidden"> (-)</span>', "chrQ2 (-)"))
  # The lines are at the ends of the sequences, and nowhere else.
  xlines <- Filter(\(shape) shape$xref == "x", layout$shapes)
  ylines <- Filter(\(shape) shape$yref == "y", layout$shapes)
  expect_equal(vapply(xlines, \(shape) shape$x0, numeric(1)), c(0, 900))
  expect_equal(vapply(ylines, \(shape) shape$y0, numeric(1)), c(0, 400, 1000))
  # Plus the frame of the panel (theme_bw()), in coordinates of the page.
  expect_length(layout$shapes, 6)
  expect_false(layout$xaxis$showgrid)
  expect_false(layout$yaxis$showgrid)
})

test_that("oxfordPlotToPlotly displays the coordinates of each alignment on its line", {
  skip_if_not_installed("plotly")
  gb <- permutationVectorToGBreaks(c(1, 2, 3, -8, 5, 6, 7, -4), qsplit = c(3, 5))
  p  <- makeOxfordPlots(gb)
  pl <- oxfordPlotToPlotly(p)
  seen <- character(0)
  for (trace in pl$x$data) {
    expect_identical(trace$hoverinfo, "text")
    vertex <- ! is.na(trace$x)
    row    <- match(trace$text[vertex], p$data$text)
    # Each end of a line has the text of the alignment that the line represents.
    expect_true(all(trace$x[vertex] == p$data$start[row] | trace$x[vertex] == p$data$end[row]))
    seen <- c(seen, trace$text[vertex])
  }
  # All alignments are there, with their coordinates and strand in the input,
  # including on the reverse-complemented sequence.
  expect_setequal(seen, paste0(as.character(gb), "<br>", as.character(gb$query)))
  expect_true("chrT1:400-489:-<br>chrQ2:500-589" %in% seen)
})

test_that("oxfordPlotToPlotly draws with WebGL or as vector graphics, without warning", {
  skip_if_not_installed("plotly")
  types <- \(pl) vapply(pl$x$data, \(trace) trace$type, character(1))
  for (type in c("line", "point")) {
    p <- makeOxfordPlots(exampleTranslocation, type = type)
    expect_no_warning(withGL  <- oxfordPlotToPlotly(p))
    expect_no_warning(withSVG <- oxfordPlotToPlotly(p, webgl = FALSE))
    expect_setequal(types(withGL),  "scattergl")
    expect_setequal(types(withSVG), "scatter")
    # plotly checks the attributes of a plot when it is displayed, and keeps
    # the type of its traces.
    expect_no_warning(built <- plotly::plotly_build(withGL))
    expect_setequal(types(built), "scattergl")
    expect_no_warning(plotly::plotly_build(withSVG))
  }
})

test_that("oxfordPlotToPlotly follows the modifications of the plot", {
  skip_if_not_installed("plotly")
  p <- makeOxfordPlots(exampleInversion)
  # An axis whose scale was replaced is left as ggplotly() made it.
  replaced <- suppressMessages(p + ggplot2::scale_x_continuous())
  layout   <- oxfordPlotToPlotly(replaced)$x$layout
  expect_gt(length(layout$xaxis$tickvals), 1)
  expect_identical(as.character(layout$yaxis$ticktext), "chrB")
  expect_identical(vapply(layout$shapes, \(shape) shape$yref, character(1)), c("paper", "y", "y"))
  # A theme without grid gives no lines between the sequences.
  layout <- oxfordPlotToPlotly(p + ggplot2::theme(panel.grid = ggplot2::element_blank()))$x$layout
  expect_length(Filter(\(shape) shape$yref != "paper", layout$shapes), 0)
  expect_identical(as.character(layout$xaxis$ticktext), "chrA")
  # The lines have the colour of the grid, and are added to the other shapes.
  layout <- oxfordPlotToPlotly(p + ggplot2::theme_bw())$x$layout
  lines  <- Filter(\(shape) shape$type == "line", layout$shapes)
  expect_length(lines, 4)
  expect_setequal(vapply(lines, \(shape) shape$line$color, character(1)), layout$xaxis$gridcolor)
  expect_gt(length(layout$shapes), 4)
})

test_that("oxfordPlotToPlotly handles plots without alignments, and other plots", {
  skip_if_not_installed("plotly")
  expect_no_warning(plotly::plotly_build(oxfordPlotToPlotly(makeOxfordPlots(exampleInversion, type = "none"))))
  expect_no_warning(plotly::plotly_build(oxfordPlotToPlotly(makeOxfordPlots(exampleInversion[0]))))
  # A plot without text to display shows the default text of ggplotly().
  p  <- ggplot2::ggplot(data.frame(x = 1:2, y = 1:2), ggplot2::aes(x, y)) + ggplot2::geom_point()
  pl <- oxfordPlotToPlotly(p, webgl = FALSE)
  expect_match(pl$x$data[[1]]$text[1], "x: 1")
  expect_error(oxfordPlotToPlotly(exampleInversion), "makeOxfordPlots")
})

test_that("plotmathToText converts axis labels to the markup of plotly", {
  expect_identical(plotmathToText(c("chrA", "chrB")), c("chrA", "chrB"))
  labels <- expression(paste("chrA", " (-)"), paste("chrB", phantom(" (-)")), alpha[1], "chrC")
  expect_identical(plotmathToText(labels),
                   c("chrA (-)", 'chrB<span style="visibility:hidden"> (-)</span>', "alpha[1]", "chrC"))
})

test_that("oxfordPlotToPlotly gives the browser what it needs to show positions when zooming in", {
  skip_if_not_installed("plotly")
  skip_if_not_installed("htmlwidgets")
  gb <- permutationVectorToGBreaks(c(1, 2, 3, -8, 5, 6, 7, -4), qsplit = c(3, 5))
  pl <- makeOxfordPlots(gb) |> oxfordPlotToPlotly()
  expect_length(pl$jsHooks$render, 1)
  axes <- pl$jsHooks$render[[1]]$data
  expect_equal(as.numeric(axes$xaxis$bounds), c(0, 900))
  expect_identical(as.character(axes$xaxis$name), "chrT1")
  expect_identical(as.logical(axes$xaxis$flipped), FALSE)
  expect_equal(as.numeric(axes$yaxis$bounds), c(0, 400, 1000))
  expect_identical(as.character(axes$yaxis$name), c("chrQ1", "chrQ2"))
  expect_identical(as.logical(axes$yaxis$flipped), c(FALSE, TRUE))
  expect_identical(axes$yaxis$text, pl$x$layout$yaxis$ticktext)
  # Single values stay arrays in JSON.
  expect_match(as.character(htmlwidgets:::toJSON(axes)), '"name":\\["chrT1"\\]')
  expect_true(pl$x$layout$yaxis$automargin)
  # Without coordinates, nothing is added.
  plain <- makeOxfordPlots(gb) |> oxfordPlotToPlotly(coordinates = FALSE)
  expect_null(plain$jsHooks$render)
  expect_error(oxfordPlotToPlotly(makeOxfordPlots(gb), coordinates = NA), "'coordinates'")
})

test_that("sequencesOnAxis reads the labels of makeOxfordPlots", {
  expect_identical(sequencesOnAxis(c("a", "b")), list(name = c("a", "b"), flipped = c(FALSE, FALSE)))
  labels <- expression(paste("chrQ1", phantom(" (-)")), "chrQ2 (-)")
  expect_identical(sequencesOnAxis(labels), list(name = c("chrQ1", "chrQ2"), flipped = c(FALSE, TRUE)))
})
