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
  col = c("strand", "seqnames", "score")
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

  Colour of the plotted dots or lines by `strand` (default), `seqnames`
  or `score`.

## Value

Returns a `ggplot2` object that can be further modified using the `+`
operator. Use `type = 'none'` to receive an object without *geom* layer.
The *query* coordinates and the strands of its data are those of the
plot, that is, of the reverse complement for the *query* sequences that
`diag` reverse-complemented.

## See also

Other plot functions:
[`bp_heatmap()`](https://oist.github.io/GenomicBreaks/reference/bp_heatmap.md),
[`bp_pair_analysis()`](https://oist.github.io/GenomicBreaks/reference/bp_pair_analysis.md),
[`feature_coverage()`](https://oist.github.io/GenomicBreaks/reference/feature_coverage.md),
[`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md)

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

```
