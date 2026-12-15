# Make Oxford Plots

Takes a
[`GBreaks`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
object and prepares an Oxford (macrosynteny) of the coordinates of the
*query* ranges against the *target* ranges after concatenating them.

## Usage

``` r
makeOxfordPlots(
  gb,
  sp1Name = "target",
  sp2Name = "query",
  sp1ChrArms = NULL,
  sp2ChrArms = NULL,
  type = c("line", "point", "none"),
  size = 1,
  diag = TRUE,
  col = "strand",
  resolution = NULL,
  minPixels = 0
)
```

## Arguments

- gb:

  A `GBreaks` object

- sp1Name:

  Name of the first species (default: sp1)

- sp2Name:

  Name of the second species (default: sp2)

- sp1ChrArms:

  A `GBreaks` object of chromosome arms in sp1 genome

- sp2ChrArms:

  A `GBreaks` object of chromosome arms in sp2 genome

- type:

  The type of the plot (`point`, `line` or `none`)

- size:

  The size of the plotted dots, or the width of the plotted segments.

- diag:

  Diagonalise the plot by reordering the *query* sequence levels (see
  [`orderQuerySeqLevels()`](https://oist.github.io/GenomicBreaks/reference/orderQuerySeqLevels.md))
  and, when there is more than one, by reverse-complementing those that
  are aligned in the opposite orientation (see
  [`orientQuerySeqLevels()`](https://oist.github.io/GenomicBreaks/reference/orientQuerySeqLevels.md)).
  The names of the reverse-complemented sequences are followed by `(-)`.
  Instead of `TRUE`, `diag` can be a `GBreaks` object, such as the one
  from which `gb` was extracted: the *query* sequences that are
  reverse-complemented in its plot are then reverse-complemented in this
  one, even if it shows only one of them, so that the two plots can be
  compared.

- col:

  Colour of the plotted dots or lines by `strand` (default), `seqnames`,
  `score`, or (experimental) the name of any other metadata column of
  `gb`, such as one made with
  [`svTypeOfAlignments()`](https://oist.github.io/GenomicBreaks/reference/svTypeOfAlignments.md).

- resolution:

  Simplify the plot so that it looks the same as the complete one in an
  image where the longest axis has this number of pixels (see the
  section *Simplification*). The default, `NULL`, plots each alignment.

- minPixels:

  With `resolution`, remove the lines that are shorter than this number
  of pixels after the simplification. The default, `0`, removes none.

## Value

Returns a `ggplot2` object that can be further modified using the `+`
operator. Use `type = 'none'` to receive an object without *geom* layer.
The *query* coordinates and the strands of its data are those of the
plot, that is, of the reverse complement for the *query* sequences that
`diag` reverse-complemented. The `text` column of its data gives the
coordinates of each alignment in `gb`: the *target* range with its
strand, then the *query* range. It is mapped to an aesthetic of the same
name, which `ggplot2` does not draw, and which interactive plots display
when the pointer is on an alignment (see
[`oxfordPlotToPlotly()`](https://oist.github.io/GenomicBreaks/reference/oxfordPlotToPlotly.md)).

With `resolution`, the data has one row per line. For a line that
replaces several alignments, the text gives the ranges that they span on
each genome and their number, and the score is the sum of their scores.

## Simplification

Each alignment is one line of the plot, however short: with tens of
thousands of alignments, the files saved in vector formats (SVG, PDF)
are heavy and slow to display, although most lines are too short or too
close to each other to be told apart. `resolution` gives the size of the
smallest detail that needs to be drawn, the *pixel*: the length of the
longest axis divided by `resolution`. A value of 10,000 is enough for a
figure of 18 cm at 1,400 pixels per inch, or a poster of 84 cm (A0
format) at 300 pixels per inch.

The lines that are on the same diagonal (less than one pixel apart
across it), between the same sequences and of the same colour, are
replaced by one line when the gaps between them are shorter than one
pixel. The new line goes from the start of the first one to the end of
the last one, so that the lines that are not merged are not changed, and
that the new lines pass at less than one pixel of the ones that they
replace. With `type = "point"`, one point is kept per pixel and per
colour. With `col = "score"`, only alignments of the same score are
merged: prefer the other colours.

A line shorter than one pixel is drawn as a dot of the width of the
line, which can be much wider than the sequences that it represents. In
comparisons of closely related genomes, many of these dots are isolated
alignments, away from the diagonals. `minPixels = 1` removes them, which
further reduces the size of the files, but it also removes the short
alignments that are informative: do not use it on plots that are mostly
made of dots, such as comparisons of distant genomes. See
[`keepLinked()`](https://oist.github.io/GenomicBreaks/reference/keepLinked.md)
for another way to remove isolated alignments, which considers their
neighbours instead of their length.

## See also

Other plot functions:
[`addAdjacencies()`](https://oist.github.io/GenomicBreaks/reference/addAdjacencies.md),
[`bp_heatmap()`](https://oist.github.io/GenomicBreaks/reference/bp_heatmap.md),
[`bp_pair_analysis()`](https://oist.github.io/GenomicBreaks/reference/bp_pair_analysis.md),
[`feature_coverage()`](https://oist.github.io/GenomicBreaks/reference/feature_coverage.md),
[`highlightRegions()`](https://oist.github.io/GenomicBreaks/reference/highlightRegions.md),
[`makeParallelPlot()`](https://oist.github.io/GenomicBreaks/reference/makeParallelPlot.md),
[`oxfordPlotToPlotly()`](https://oist.github.io/GenomicBreaks/reference/oxfordPlotToPlotly.md),
[`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md),
[`svTypeOfAlignments()`](https://oist.github.io/GenomicBreaks/reference/svTypeOfAlignments.md)

## Author

Aleksandra Bliznina

Charles Plessy

## Examples

``` r
makeOxfordPlots(exampleTranslocation)

makeOxfordPlots(exampleTranslocation, type = "p")


# chrQ2 is aligned in the opposite orientation and carries an inversion
# longer than its flanks.  It is reverse-complemented when diagonalising.
gb <- permutationVectorToGBreaks(c(1, 2, 3, -8, 5, 6, 7, -4), qsplit = c(3, 5))
makeOxfordPlots(gb)

makeOxfordPlots(gb, diag = FALSE)


# Zoomed on the inversion, chrQ2 is not reverse-complemented, as it is the
# only query sequence of the plot.  To compare with the plot of the whole
# object, orient it as in that plot.
sv  <- iterateSVs(gb)
inv <- zoomOn(gb, sv[sv$type == "Inv"], expand = 0.2)
makeOxfordPlots(inv)

makeOxfordPlots(inv, diag = gb)


# In an image of 50 pixels, the gaps between the alignments could not be
# seen: the alignments that follow each other are drawn as one line.
makeOxfordPlots(gb, resolution = 50)

makeOxfordPlots(gb, resolution = 50)$data
#>   start end strand query.start query.end seqnames score
#> 1   100 389      +         100       389    chrT1    NA
#> 2   400 489      +         412       501    chrT1    NA
#> 3   500 789      -         801       512    chrT1    NA
#> 4   800 889      +         812       901    chrT1    NA
#>                                               text
#> 1 chrT1:100-389:+<br>chrQ1:100-389<br>3 alignments
#> 2                 chrT1:400-489:-<br>chrQ2:500-589
#> 3 chrT1:500-789:+<br>chrQ2:200-489<br>3 alignments
#> 4                 chrT1:800-889:-<br>chrQ2:100-189
```
