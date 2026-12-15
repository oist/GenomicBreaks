# Highlight regions in an Oxford plot

Adds rectangles to a plot made by
[`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md),
for instance around the inversions found by
[`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md),
and dots at their breakpoints.

## Usage

``` r
highlightRegions(
  p,
  regions,
  resolution = 1000,
  minPixels = 1,
  small = c("drop", "enlarge"),
  fill = NA,
  alpha = 0.25,
  colour = "darkorange3",
  linewidth = 0.4,
  linetype = "solid",
  breakpoints = TRUE,
  pointSize = 1.5,
  above = TRUE,
  shape = c("box", "arc", "none"),
  bulge = 1
)
```

## Arguments

- p:

  A plot made by
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md).

- regions:

  A
  [`GBreaks`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
  object, such as the inversions found by
  [`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md):
  each range becomes a rectangle spanning its *target* and its *query*
  coordinates. Or a `GRanges` object of *target* coordinates, which
  become bands across the whole plot.

- resolution, minPixels:

  Size of the smallest rectangle drawn: a rectangle whose sides are both
  shorter than `minPixels` pixels, a pixel being the length of the
  longest axis divided by `resolution`, is dropped (`small = "drop"`,
  its breakpoints being still drawn) or drawn with this size around its
  centre (`small = "enlarge"`).

- small:

  What to do with the rectangles smaller than `minPixels`.

- fill:

  Colour of the inside of the rectangles (none by default), or a column
  of `regions` that gives it, such as `"type"`.

- alpha:

  Opacity of the inside of the rectangles.

- colour, linewidth:

  Colour and width of the outline of the rectangles; the colour is also
  the colour of the dots.

- linetype:

  Type of the outline, or a column of `regions` that gives it, such as
  `"iteration"`, to tell apart the inversions found at each iteration of
  [`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md).

- breakpoints:

  Draw the breakpoints of the inversions as dots.

- pointSize:

  Size of the dots.

- above:

  Draw the rectangles over the alignments (default) or under them. The
  dots are always drawn over them.

- shape:

  Draw each inversion as a rectangle (`"box"`), or as two arcs
  (`"arc"`), one for each genome, on each side of the diagonal of its
  flanks. The *target* arc joins the target breakpoints (X1 to X2) and
  bulges towards the corner of the box at (X2, Y1); the *query* arc
  joins the query breakpoints (Y1 to Y2) and bulges towards the corner
  at (X1, Y2). Their ends are the projections of X1, X2, Y1 and Y2 on
  the diagonal of the flanks: the two arcs meet at the breakpoints when
  the inversion has the same length on both genomes, and their ends are
  shifted along the diagonal when it does not. Nested inversions give
  nested pairs of arcs, and overlapping ones crossing pairs. Regions
  without two breakpoints get no arcs. With `shape = "none"`, only the
  breakpoint dots are drawn, for instance to show inversions with
  [`addAdjacencies()`](https://oist.github.io/GenomicBreaks/reference/addAdjacencies.md).

- bulge:

  Height of each arc relative to half its length: 1 (default) draws half
  circles, so that an inversion of the same length on both genomes is a
  circle around its inverted alignments; smaller values flatten the
  arcs.

## Value

The plot with one or two more layers. Their data have a column `text`,
which
[`oxfordPlotToPlotly()`](https://oist.github.io/GenomicBreaks/reference/oxfordPlotToPlotly.md)
displays when pointing at a corner of a rectangle or at a dot.

## Details

Each rectangle spans the *target* and the *query* range of a region. The
rectangles have no background by default, so that nested or overlapping
inversions stay visible.

When `regions` has the `tbreaks` and `qbreaks` columns of
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
and
[`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md),
the rectangles go to the middle of the breakpoint regions on each side
of the range (where a range has none on one side, to the end of the
range), and a dot is drawn at each breakpoint of each inversion, on a
corner of its rectangle: bottom-left and top-right when the inversion is
on the `-` strand (its flanks on the `+` strand), top-left and
bottom-right otherwise. These are the corners on the diagonal of the
flanks, where their lines stop. When an inversion has three breakpoint
regions on a genome (some triple inversions), the middle one, which is
inside the range, is not used. Unlike the rectangles, the dots keep the
same size whatever the scale of the plot, so that inversions too small
to be seen as rectangles are still shown.

## Note

Experimental: the name, the arguments and the result of this function
may change in a minor release of the package, without a change of its
major version number.

## See also

Other plot functions:
[`addAdjacencies()`](https://oist.github.io/GenomicBreaks/reference/addAdjacencies.md),
[`bp_heatmap()`](https://oist.github.io/GenomicBreaks/reference/bp_heatmap.md),
[`bp_pair_analysis()`](https://oist.github.io/GenomicBreaks/reference/bp_pair_analysis.md),
[`feature_coverage()`](https://oist.github.io/GenomicBreaks/reference/feature_coverage.md),
[`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md),
[`makeParallelPlot()`](https://oist.github.io/GenomicBreaks/reference/makeParallelPlot.md),
[`oxfordPlotToPlotly()`](https://oist.github.io/GenomicBreaks/reference/oxfordPlotToPlotly.md),
[`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md),
[`svTypeOfAlignments()`](https://oist.github.io/GenomicBreaks/reference/svTypeOfAlignments.md)

Other Structural variants:
[`StructuralVariants`](https://oist.github.io/GenomicBreaks/reference/StructuralVariants.md),
[`breakpointsInInversions()`](https://oist.github.io/GenomicBreaks/reference/breakpointsInInversions.md),
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md),
[`findWindows()`](https://oist.github.io/GenomicBreaks/reference/findWindows.md),
[`flagPairs()`](https://oist.github.io/GenomicBreaks/reference/flagPairs.md),
[`makeParallelPlot()`](https://oist.github.io/GenomicBreaks/reference/makeParallelPlot.md),
[`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md),
[`structuralVariantPatterns()`](https://oist.github.io/GenomicBreaks/reference/structuralVariantPatterns.md),
[`svTypeOfAlignments()`](https://oist.github.io/GenomicBreaks/reference/svTypeOfAlignments.md),
[`zoomOn()`](https://oist.github.io/GenomicBreaks/reference/zoomOn.md)

## Author

Claude Opus 5.5 (Anthropic), prompted by Charles Plessy

## Examples

``` r
sv <- iterateSVs(exampleClownInversion)
makeOxfordPlots(exampleClownInversion) |> highlightRegions(sv)

makeOxfordPlots(exampleClownInversion) |>
  highlightRegions(sv, linetype = "iteration")

```
