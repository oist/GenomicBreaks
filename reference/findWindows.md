# Find the windows between colinear flanks

Finds the windows of consecutive ranges of a
[`GBreaks`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
object that start and end with colinear flanks, whatever the order and
orientation of the ranges between them, and reports each window with its
pattern.
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
searches an object for the patterns of a list; `findWindows()` tells
which patterns the object has, on the list or not (experimental).

## Usage

``` r
findWindows(gb, maxCentral = 8, tol = Inf)
```

## Arguments

- gb:

  A
  [`GBreaks`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
  object, sorted (see
  [`isSorted()`](https://oist.github.io/GenomicBreaks/reference/isSorted.md)).

- maxCentral:

  Largest number of ranges between the flanks of a window.

- tol:

  Ranges separated by more than `tol` unaligned bases, on either genome,
  are not consecutive.

## Value

A `GBreaks` object with one range per window. Its *target* range and its
`query` range cover the ranges between the flanks on each genome, and
its strand is the strand of the flanks, as the ranges between them can
have both orientations (the structural variants of
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
are on the strand of their rearranged ranges). Metadata columns:

- `score`: the width on the *target* genome;

- `pattern`: the pattern of the window, with its flanks, such as
  `X a b c Y`;

- `name`: the name of the structural variants that
  [`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  finds with this pattern, such as `Twi a b`, or `NA` when the pattern
  is not in the list of
  [`structuralVariantPatterns()`](https://oist.github.io/GenomicBreaks/reference/structuralVariantPatterns.md);

- `tbreaks`, `qbreaks`:
  [`GenomicRanges::GRangesList`](https://rdrr.io/pkg/GenomicRanges/man/GRangesList-class.html)
  objects of the junctions of the window on each genome, sorted along
  each genome: the bases between two ranges of the window that are
  neighbours on that genome, as a range of width zero when they are
  adjacent;

- `index`: an
  [`IRanges::IRanges`](https://rdrr.io/pkg/IRanges/man/IRanges-constructor.html)
  object of the positions in `gb` of the ranges between the flanks.

The windows are ordered by the position of their left flank.

## Details

A window is made of consecutive ranges on the *target* genome, as in
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md):
it starts and ends with a *flank*, `X` and `Y`, and the ranges between
the flanks are called `A`, `B`, `C`... in *target* order. Its pattern is
the order of its ranges on the *query* genome, read in the direction of
the flanks, with each range in upper case when it has the same
orientation as the flanks, and in lower case otherwise.

`findWindows()` reports the windows that:

- are one block on each genome: their ranges are consecutive on one
  sequence of the *target* genome and on one sequence of the *query*
  genome;

- have colinear flanks: `X` and `Y` are at the two ends of the block on
  the *query* genome too, on the same strand and in the order of that
  strand, so that the pattern reads `X ... Y`;

- have no colinear neighbours: every junction between two of their
  ranges is a breakpoint;

- are minimal: they contain no smaller window with these properties.

The windows are found without a list of patterns. The `name` column
tells which patterns are in the list of
[`structuralVariantPatterns()`](https://oist.github.io/GenomicBreaks/reference/structuralVariantPatterns.md).
The patterns that are not can be ones that transpositions explain, such
as `X B A Y`, where
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
finds two exchanged neighbours, or ones that
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
does not explain, such as `X a b c Y`.

A window that contains a smaller one is not reported. It can be found
after the removal of the rearranged ranges of the smaller one, with
[`removeSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md),
which takes the windows found by `findWindows()` like the structural
variants found by
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md).

## Note

Coalesce the object first, with
[`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md):
the windows that contain colinear neighbours are not reported. As for
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md),
the object must be a one-to-one alignment: `findWindows()` warns when
ranges overlap. Ranges on the `*` strand are in no window. A
transposition is seen as a window only when the two places of the moved
range are within one, as for two exchanged neighbours (`X B A Y`): a
range moved to another sequence is in no window, and only
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
finds it.

## See also

Other Structural variants:
[`StructuralVariants`](https://oist.github.io/GenomicBreaks/reference/StructuralVariants.md),
[`breakpointsInInversions()`](https://oist.github.io/GenomicBreaks/reference/breakpointsInInversions.md),
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md),
[`flagPairs()`](https://oist.github.io/GenomicBreaks/reference/flagPairs.md),
[`highlightRegions()`](https://oist.github.io/GenomicBreaks/reference/highlightRegions.md),
[`makeParallelPlot()`](https://oist.github.io/GenomicBreaks/reference/makeParallelPlot.md),
[`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md),
[`structuralVariantPatterns()`](https://oist.github.io/GenomicBreaks/reference/structuralVariantPatterns.md),
[`svTypeOfAlignments()`](https://oist.github.io/GenomicBreaks/reference/svTypeOfAlignments.md),
[`zoomOn()`](https://oist.github.io/GenomicBreaks/reference/zoomOn.md)

## Author

Claude Fable 5.2 (Anthropic), prompted by Charles Plessy

## Examples

``` r
# An inversion: the pattern is in the list
findWindows(exampleInversion)
#> GBreaks object with 1 range and 7 metadata columns:
#>       seqnames    ranges strand |        query     score     pattern
#>          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <character>
#>   [1]     chrA   210-291      + | chrB:210-291        82       X a Y
#>              name                   tbreaks                   qbreaks     index
#>       <character>             <GRangesList>             <GRangesList> <IRanges>
#>   [1]       Inv a chrA:191-209,chrA:292-300 chrB:191-209,chrB:292-300         2
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome

# Three neighbouring inversions: findSVs() has no pattern for them
gb <- permutationVectorToGBreaks(c(1, -2, -3, -4, 5))
findSVs(gb)
#> GBreaks object with 0 ranges and 7 metadata columns:
#>    seqnames    ranges strand |     query     score     type        name
#>       <Rle> <IRanges>  <Rle> | <GRanges> <integer> <factor> <character>
#>          tbreaks       qbreaks     index
#>    <GRangesList> <GRangesList> <IRanges>
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
w <- findWindows(gb)
w
#> GBreaks object with 1 range and 7 metadata columns:
#>       seqnames    ranges strand |         query     score     pattern
#>          <Rle> <IRanges>  <Rle> |     <GRanges> <integer> <character>
#>   [1]    chrT1   200-489      + | chrQ1:200-489       290   X a b c Y
#>              name                                       tbreaks
#>       <character>                                 <GRangesList>
#>   [1]        <NA> chrT1:190-199,chrT1:290-299,chrT1:390-399,...
#>                                             qbreaks     index
#>                                       <GRangesList> <IRanges>
#>   [1] chrQ1:190-199,chrQ1:290-299,chrQ1:390-399,...       2-4
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
w$tbreaks
#> GRangesList object of length 1:
#> [[1]]
#> GRanges object with 4 ranges and 0 metadata columns:
#>       seqnames    ranges strand
#>          <Rle> <IRanges>  <Rle>
#>   [1]    chrT1   190-199      *
#>   [2]    chrT1   290-299      *
#>   [3]    chrT1   390-399      *
#>   [4]    chrT1   490-499      *
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
#> 

# Two exchanged neighbours: a window that findSVs() explains by a
# transposition
gb <- permutationVectorToGBreaks(c(1, 3, 2, 4))
findWindows(gb)
#> GBreaks object with 1 range and 7 metadata columns:
#>       seqnames    ranges strand |         query     score     pattern
#>          <Rle> <IRanges>  <Rle> |     <GRanges> <integer> <character>
#>   [1]    chrT1   200-389      + | chrQ1:200-389       190     X B A Y
#>              name                                   tbreaks
#>       <character>                             <GRangesList>
#>   [1]        <NA> chrT1:190-199,chrT1:290-299,chrT1:390-399
#>                                         qbreaks     index
#>                                   <GRangesList> <IRanges>
#>   [1] chrQ1:190-199,chrQ1:290-299,chrQ1:390-399       2-3
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
findSVs(gb)
#> GBreaks object with 1 range and 7 metadata columns:
#>       seqnames    ranges strand |         query     score     type        name
#>          <Rle> <IRanges>  <Rle> |     <GRanges> <integer> <factor> <character>
#>   [1]    chrT1   200-389      + | chrQ1:200-389       190      Tra     Tra B A
#>                                         tbreaks
#>                                   <GRangesList>
#>   [1] chrT1:190-199,chrT1:290-299,chrT1:390-399
#>                                         qbreaks     index
#>                                   <GRangesList> <IRanges>
#>   [1] chrQ1:190-199,chrQ1:290-299,chrQ1:390-399       2-3
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome

# Windows that contain a smaller one are found once it is removed
w <- findWindows(exampleNestedInversions)
w
#> GBreaks object with 1 range and 7 metadata columns:
#>       seqnames    ranges strand |        query     score     pattern
#>          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <character>
#>   [1]     chrA   300-390      - | chrA:300-390        91       X a Y
#>              name                   tbreaks                   qbreaks     index
#>       <character>             <GRangesList>             <GRangesList> <IRanges>
#>   [1]       Inv a chrA:291-299,chrA:391-399 chrA:291-299,chrA:391-399         3
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
findWindows(removeSVs(exampleNestedInversions, w))
#> GBreaks object with 1 range and 7 metadata columns:
#>       seqnames    ranges strand |        query     score     pattern
#>          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <character>
#>   [1]     chrA   200-490      + | chrA:200-490       291       X a Y
#>              name                   tbreaks                   qbreaks     index
#>       <character>             <GRangesList>             <GRangesList> <IRanges>
#>   [1]       Inv a chrA:191-199,chrA:491-499 chrA:191-199,chrA:491-499         2
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome

# The patterns of an object, most frequent first, and the windows whose
# pattern is not in the list
gb <- permutationVectorToGBreaks(c(1, -2, 3, 5, 4, 6, -7, 8, -9, -10, -11, 12))
w <- findWindows(gb)
sort(table(w$pattern), decreasing = TRUE)
#> 
#>     X a Y   X B A Y X a b c Y 
#>         2         1         1 
w[is.na(w$name)]
#> GBreaks object with 2 ranges and 7 metadata columns:
#>       seqnames    ranges strand |          query     score     pattern
#>          <Rle> <IRanges>  <Rle> |      <GRanges> <integer> <character>
#>   [1]    chrT1   400-589      + |  chrQ1:400-589       190     X B A Y
#>   [2]    chrT1  900-1189      + | chrQ1:900-1189       290   X a b c Y
#>              name                                         tbreaks
#>       <character>                                   <GRangesList>
#>   [1]        <NA>       chrT1:390-399,chrT1:490-499,chrT1:590-599
#>   [2]        <NA> chrT1:890-899,chrT1:990-999,chrT1:1090-1099,...
#>                                               qbreaks     index
#>                                         <GRangesList> <IRanges>
#>   [1]       chrQ1:390-399,chrQ1:490-499,chrQ1:590-599       4-5
#>   [2] chrQ1:890-899,chrQ1:990-999,chrQ1:1090-1099,...      9-11
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
```
