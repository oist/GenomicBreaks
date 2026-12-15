# Breakpoints that fall in inversions

Counts, for each structural variant, its breakpoint regions that lie
within an inversion other than itself.

## Usage

``` r
breakpointsInInversions(sv, query = FALSE)
```

## Arguments

- sv:

  Structural variants, as returned by
  [`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  or
  [`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md).

- query:

  Count on the *query* genome instead of the *target* genome.

## Value

An integer vector with one element per structural variant: the number of
its breakpoint regions (`tbreaks`, or `qbreaks` when `query` is `TRUE`)
that lie within an inversion (`type` `Inv`) of `sv` other than itself. A
region that lies within several inversions is counted once. Structural
variants of all types are counted, so that the result can also tell
which transpositions fall in inversions.

## Details

Inversions can be nested, one inside the other, or overlap.
[`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
finds a nested inversion before the one that contains it, and
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
resolves overlapping inversions (the `Dbl` and `Tpl` patterns) into
inversions. In both cases, breakpoints of one inversion fall in another
one: the inner one of two nested inversions has its two breakpoints in
the outer one, and each of two overlapping inversions has one breakpoint
in the other. The number of breakpoints that fall in inversions
therefore tells how often inversions overlap or are nested, whatever the
patterns in which they were found. Neighbouring inversions (`Twi a b`)
have none: the region that they share is at the border of each.

A breakpoint region lies within an inversion when all its bases are
between the first and the last base of the range of the inversion. A
region of width zero, which is the junction between two bases, lies
within an inversion when these two bases do.

## Note

Experimental: the name and the result of this function may change.

## See also

Other Structural variants:
[`StructuralVariants`](https://oist.github.io/GenomicBreaks/reference/StructuralVariants.md),
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md),
[`findWindows()`](https://oist.github.io/GenomicBreaks/reference/findWindows.md),
[`flagPairs()`](https://oist.github.io/GenomicBreaks/reference/flagPairs.md),
[`highlightRegions()`](https://oist.github.io/GenomicBreaks/reference/highlightRegions.md),
[`makeParallelPlot()`](https://oist.github.io/GenomicBreaks/reference/makeParallelPlot.md),
[`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md),
[`structuralVariantPatterns()`](https://oist.github.io/GenomicBreaks/reference/structuralVariantPatterns.md),
[`svTypeOfAlignments()`](https://oist.github.io/GenomicBreaks/reference/svTypeOfAlignments.md),
[`zoomOn()`](https://oist.github.io/GenomicBreaks/reference/zoomOn.md)

## Author

Claude Opus 5.5 (Anthropic), prompted by Charles Plessy

## Examples

``` r
# Nested inversions: the inner one is found first, and both of its
# breakpoints fall in the outer one.
sv <- iterateSVs(exampleNestedInversions)
sv[, c("name", "iteration")]
#> GBreaks object with 2 ranges and 2 metadata columns:
#>       seqnames    ranges strand |        name iteration
#>          <Rle> <IRanges>  <Rle> | <character> <integer>
#>   [1]     chrA   300-390      + |       Inv a         1
#>   [2]     chrA   200-490      - |       Inv a         2
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
breakpointsInInversions(sv)
#> [1] 2 0

# Overlapping inversions: one breakpoint of each falls in the other.
breakpointsInInversions(findSVs(exampleDoubleInversion1))
#> [1] 1 1

# Neighbouring inversions: none.
breakpointsInInversions(findSVs(permutationVectorToGBreaks(c(1, -2, -3, 4))))
#> [1] 0 0

# The number of inversion breakpoints that fall in other inversions
sum(breakpointsInInversions(sv)[sv$type == "Inv"])
#> [1] 2
```
