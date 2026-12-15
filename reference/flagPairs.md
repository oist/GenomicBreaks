# Flag successive entries of a `GBreaks` object

Scans a sorted
[`GBreaks`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
object and issues a flag describing the relation between the current
entry and the next entry.

## Usage

``` r
flagPairs(gb, tol = Inf, details = FALSE)
```

## Arguments

- gb:

  A
  [`GBreaks()`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
  object.

- tol:

  Ranges separated by more than `tol` unaligned bases on either genome
  are not considered next to each other.

- details:

  If `TRUE`, adds a `pairsPattern` column holding the name of the window
  of two ranges (for instance `X Y`), or `NA` when the two ranges are
  not next to each other or when the class is undetermined.

## Value

Returns the `GBreaks` object with an extra `pairs` metadata column, and
a `pairsPattern` column if `details` is `TRUE`. This `pairs` column is a
factor of all flags, so that `table(gb$pairs)` always returns a vector
of the same length, reporting `0` when necessary. This allows to easily
aggregate results from multiple objects.

## Details

Because the object is sorted, the next entry on the *target* genome is
by definition following the current one unless the end of the sequence
feature (contig, scaffold, …) is reached. The two *target* ranges can be
on the same strand or on opposite strands. No difference is made between
`+/-` and `-/+` orientations because it will be arbitrary unless the
sequence features of both genomes are oriented, as in the case of
comparing chromosomal assemblies of related species.

The flag depends on the order of the two entries on the *query* genome
and on their strands, which the name of the window of two ranges that
they form summarises: the ranges, called `X` and `Y` in *target* order,
are listed in *query* order, in upper case on the plus strand and in
lower case on the minus strand (see
[`structuralVariantPatterns()`](https://oist.github.io/GenomicBreaks/reference/structuralVariantPatterns.md)
for this notation). `Col` (`X Y` or `y x`) signals colinearity with the
next entry, `Inv` (`X y`, `x Y`, `y X` or `Y x`) a change of strand
between two neighbours, as at one end of an inversion, and `Flp` (`x y`
or `Y X`) that the order of the entries is as if one hand jumped over
the other one. When the *query* ranges are not next to each other, a
`Scr` flag, for *scrambled*, is issued. Lastly, `Bnd` (for *boundary*)
signals that there is no pair to analyse because the current entry is
the last one for the current sequence level on the *target* genome. The
strand of the *query* ranges is ignored.

## Junctions that structural variants do not explain

[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
finds the ranges that match the pattern of a structural variant, and
[`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
removes them until none is found. The object that remains
(`metadata(x)$remaining`) is coalesced, so that none of its pairs is
colinear (with the same `tol`): each of them, apart from the boundaries,
is a junction of the *target* genome that no structural variant
explains, and `flagPairs()` tells them apart. An `Inv` pair is a change
of strand between two ranges that are neighbours on both genomes, as at
the breakpoint of an inversion whose other breakpoint is not seen, for
instance because it is beyond the end of a sequence. The ranges of a
`Flp` pair are neighbours on both genomes in opposite orders, as in an
exchange of two ranges that lacks the colinear flanks of a
transposition. The ranges of a `Scr` pair are not neighbours on the
*query* genome.

## Unstranded ranges (experimental)

A pair that involves a range on the `*` strand is flagged `Col` when its
ranges are adjacent on the *query* genome in an order compatible with
colinearity, `Scr` when they are not adjacent, and `NA` when they are
adjacent but their class depends on the unknown strand (`Inv` or `Flp`).
This behaviour may change in future versions.

## See also

Other Colinearity functions:
[`GOC()`](https://oist.github.io/GenomicBreaks/reference/GOC.md),
[`bridgeRegions()`](https://oist.github.io/GenomicBreaks/reference/bridgeRegions.md),
[`chain_contigs()`](https://oist.github.io/GenomicBreaks/reference/chain_contigs.md),
[`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md),
[`dist2next()`](https://oist.github.io/GenomicBreaks/reference/dist2next.md)

Other Structural variants:
[`StructuralVariants`](https://oist.github.io/GenomicBreaks/reference/StructuralVariants.md),
[`breakpointsInInversions()`](https://oist.github.io/GenomicBreaks/reference/breakpointsInInversions.md),
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md),
[`findWindows()`](https://oist.github.io/GenomicBreaks/reference/findWindows.md),
[`highlightRegions()`](https://oist.github.io/GenomicBreaks/reference/highlightRegions.md),
[`makeParallelPlot()`](https://oist.github.io/GenomicBreaks/reference/makeParallelPlot.md),
[`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md),
[`structuralVariantPatterns()`](https://oist.github.io/GenomicBreaks/reference/structuralVariantPatterns.md),
[`svTypeOfAlignments()`](https://oist.github.io/GenomicBreaks/reference/svTypeOfAlignments.md),
[`zoomOn()`](https://oist.github.io/GenomicBreaks/reference/zoomOn.md)

## Examples

``` r
flagPairs(exampleInversion)
#> GBreaks object with 3 ranges and 2 metadata columns:
#>       seqnames    ranges strand |        query    pairs
#>          <Rle> <IRanges>  <Rle> |    <GRanges> <factor>
#>   [1]     chrA   100-190      + | chrB:100-190      Inv
#>   [2]     chrA   210-291      - | chrB:210-291      Inv
#>   [3]     chrA   301-400      + | chrB:301-400      Bnd
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
flagPairs(exampleTranslocation)
#> GBreaks object with 3 ranges and 2 metadata columns:
#>       seqnames    ranges strand |        query    pairs
#>          <Rle> <IRanges>  <Rle> |    <GRanges> <factor>
#>   [1]     chrA   100-200      + | chrB:100-200      Scr
#>   [2]     chrA   201-300      + | chrC:201-300      Scr
#>   [3]     chrA   301-400      + | chrB:301-400      Bnd
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome

# How the pair classes are defined:
GenomicBreaks:::allPossiblePairClasses
#>   name pair
#> 1  X Y  Col
#> 2  y x  Col
#> 3  X y  Inv
#> 4  x Y  Inv
#> 5  y X  Inv
#> 6  Y x  Inv
#> 7  x y  Flp
#> 8  Y X  Flp

# The junctions that structural variants do not explain: an inversion at
# the end of a sequence has one flank only, and matches no pattern.
gb <- permutationVectorToGBreaks(c(1, 2, -3, 4, -5))
# Scale 0: the ranges of this example are narrower than the default scales.
sv <- iterateSVs(gb, scales = 0)
sv
#> GBreaks object with 1 range and 8 metadata columns:
#>       seqnames    ranges strand |         query     score     type        name
#>          <Rle> <IRanges>  <Rle> |     <GRanges> <integer> <factor> <character>
#>   [1]    chrT1   300-389      - | chrQ1:300-389        90      Inv       Inv a
#>                           tbreaks                     qbreaks iteration
#>                     <GRangesList>               <GRangesList> <integer>
#>   [1] chrT1:290-299,chrT1:390-399 chrQ1:290-299,chrQ1:390-399         1
#>           scale
#>       <numeric>
#>   [1]         0
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
flagPairs(metadata(sv)$remaining)
#> GBreaks object with 2 ranges and 3 metadata columns:
#>       seqnames    ranges strand |         query     score    pairs
#>          <Rle> <IRanges>  <Rle> |     <GRanges> <integer> <factor>
#>   [1]    chrT1   100-489      + | chrQ1:100-489       390      Inv
#>   [2]    chrT1   500-589      - | chrQ1:500-589        90      Bnd
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
table(flagPairs(metadata(sv)$remaining)$pairs)
#> 
#> Col Inv Flp Scr Bnd 
#>   0   1   0   0   1 
```
