# Parallel plot of a pair of sequences, with their inversions

Draws one sequence of the *target* genome and one of the *query* genome
as two parallel bars, with each alignment as a ribbon between them, and
optionally the inversions found by
[`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
or
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
as arcs.

## Usage

``` r
makeParallelPlot(
  gb,
  chrT = NULL,
  chrQ = NULL,
  sv = NULL,
  window = NULL,
  arcHeight = 0.35,
  palette = NULL
)
```

## Arguments

- gb:

  A
  [`GBreaks`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
  object.

- chrT:

  A sequence of the *target* genome. Defaults to the first one.

- chrQ:

  A sequence of the *query* genome. Defaults to the one with the longest
  total of alignments with `chrT`.

- sv:

  Structural variants of `gb`, such as found by
  [`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md).

- window:

  Range of `chrT` to plot (two numbers). The range of `chrQ` is then the
  one of the alignments of the window that are in no structural variant
  or in an inversion, without the extreme 1 %.

- arcHeight:

  Height of the arc of the largest inversion, as a fraction of the
  distance between the bars.

- palette:

  Colours of the inversions, recycled.

## Value

A `ggplot2` object.

## Details

The *target* sequence is on top and the *query* sequence below. A ribbon
is crossed when its alignment is reversed. The query sequence is
reverse-complemented when the covariance of the alignment coordinates is
negative, as in
[`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md).

When `sv` is given, the alignments contained in translocations (see
[`svTypeOfAlignments()`](https://oist.github.io/GenomicBreaks/reference/svTypeOfAlignments.md))
are drawn in grey, and each inversion is drawn in its own colour as:

- an arc above the target bar between its two breakpoints on the target
  genome, and an arc below the query bar between its two breakpoints on
  the query genome, at the middle of the breakpoint regions. The height
  of an arc grows with the square root of the width of the inversion, so
  that nested inversions give nested arcs, and overlapping inversions
  crossing arcs;

- two connectors, each joining a breakpoint on the target genome to the
  same breakpoint on the query genome, which frame the crossed ribbons
  of the inversion;

- dots at the breakpoints on both bars, and over the largest arcs a
  label with the length of the inversion on the *target* genome.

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
[`highlightRegions()`](https://oist.github.io/GenomicBreaks/reference/highlightRegions.md),
[`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md),
[`oxfordPlotToPlotly()`](https://oist.github.io/GenomicBreaks/reference/oxfordPlotToPlotly.md),
[`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md),
[`svTypeOfAlignments()`](https://oist.github.io/GenomicBreaks/reference/svTypeOfAlignments.md)

Other Structural variants:
[`StructuralVariants`](https://oist.github.io/GenomicBreaks/reference/StructuralVariants.md),
[`breakpointsInInversions()`](https://oist.github.io/GenomicBreaks/reference/breakpointsInInversions.md),
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md),
[`findWindows()`](https://oist.github.io/GenomicBreaks/reference/findWindows.md),
[`flagPairs()`](https://oist.github.io/GenomicBreaks/reference/flagPairs.md),
[`highlightRegions()`](https://oist.github.io/GenomicBreaks/reference/highlightRegions.md),
[`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md),
[`structuralVariantPatterns()`](https://oist.github.io/GenomicBreaks/reference/structuralVariantPatterns.md),
[`svTypeOfAlignments()`](https://oist.github.io/GenomicBreaks/reference/svTypeOfAlignments.md),
[`zoomOn()`](https://oist.github.io/GenomicBreaks/reference/zoomOn.md)

## Author

Claude Opus 5.5 (Anthropic), prompted by Charles Plessy

## Examples

``` r
makeParallelPlot(exampleClownInversion, sv = iterateSVs(exampleClownInversion))

makeParallelPlot(exampleInversion)

```
