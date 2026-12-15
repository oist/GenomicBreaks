# Link neighbouring alignments in an Oxford plot

Adds to a plot made by
[`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
a link between the ends of each pair of alignments that follow each
other on a sequence of one genome.

## Usage

``` r
addAdjacencies(
  p,
  gb,
  genome = c("query", "target", "both"),
  style = c("arrow", "arc"),
  minLength = 0,
  curvature = 0.5,
  colour = c(query = "purple3", target = "grey35"),
  linewidth = 0.4
)
```

## Arguments

- p:

  A plot made by
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md).

- gb:

  The
  [`GBreaks`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
  object whose neighbours are linked, usually the one from which `p` was
  made, or a part of it.

- genome:

  Link the neighbours on the `"query"` genome, the `"target"` genome, or
  `"both"`.

- style:

  Draw the links as straight arrows that show the direction of the
  genome (`"arrow"`, default), or as arcs (`"arc"`) that bulge away from
  the diagonal of their pair of sequences.

- minLength:

  Links shorter than this, in bases (the units of the plot), are not
  drawn.

- curvature:

  Curvature of the arcs (see
  [`ggplot2::geom_curve()`](https://ggplot2.tidyverse.org/reference/geom_segment.html));
  its sign is chosen for each link.

- colour:

  Colours of the links of each genome, as a vector named `query` and
  `target`.

- linewidth:

  Width of the links.

## Value

The plot with one or more layers of links.

## Details

On the *query* genome, a link goes from the point where an alignment
ends on that genome to the point where the next one starts. The two
points are at almost the same height, so that the links are nearly
horizontal and trace the query genome through the plot. On the *target*
genome, the links are nearly vertical. Between colinear neighbours, a
link is a short step along the diagonal; at a breakpoint, it jumps to
the next block. An inversion between colinear flanks gives two links,
from the end of one flank to the far end of the inversion, and from its
other end to the other flank.

The links are drawn from the alignments as given, so that coalescing or
removing alignments first (for instance with
[`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md),
[`keepLinked()`](https://oist.github.io/GenomicBreaks/reference/keepLinked.md)
or
[`removeSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md))
changes which ones are neighbours. In a plot of many alignments,
`minLength` hides the steps between colinear neighbours.

## Note

Experimental: the name, the arguments and the result of this function
may change in a minor release of the package, without a change of its
major version number.

## See also

Other plot functions:
[`bp_heatmap()`](https://oist.github.io/GenomicBreaks/reference/bp_heatmap.md),
[`bp_pair_analysis()`](https://oist.github.io/GenomicBreaks/reference/bp_pair_analysis.md),
[`feature_coverage()`](https://oist.github.io/GenomicBreaks/reference/feature_coverage.md),
[`highlightRegions()`](https://oist.github.io/GenomicBreaks/reference/highlightRegions.md),
[`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md),
[`makeParallelPlot()`](https://oist.github.io/GenomicBreaks/reference/makeParallelPlot.md),
[`oxfordPlotToPlotly()`](https://oist.github.io/GenomicBreaks/reference/oxfordPlotToPlotly.md),
[`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md),
[`svTypeOfAlignments()`](https://oist.github.io/GenomicBreaks/reference/svTypeOfAlignments.md)

## Author

Claude Opus 5.5 (Anthropic), prompted by Charles Plessy

## Examples

``` r
query <- c(1, 8, -6, -5, 3, 4, -2, 7, 9, 10)  # blocks in query order
v <- integer(10)
v[abs(query)] <- sign(query) * seq_along(query)
gb <- permutationVectorToGBreaks(v)
makeOxfordPlots(gb) |> addAdjacencies(gb)

makeOxfordPlots(gb) |> addAdjacencies(gb, genome = "target")

# With the breakpoints of the inversions
makeOxfordPlots(gb) |>
  highlightRegions(iterateSVs(gb), shape = "none") |>
  addAdjacencies(gb)

```
