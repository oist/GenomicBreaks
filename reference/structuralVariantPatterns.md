# Patterns of structural variants

Lists the patterns that
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
matches in windows of consecutive ranges.

## Usage

``` r
structuralVariantPatterns()
```

## Value

A
[`S4Vectors::DataFrame`](https://rdrr.io/pkg/S4Vectors/man/DataFrame-class.html)
with one row per pattern and the columns:

- `type`: factor, with the levels `Inv`, `Twi`, `Dbl` and `Tpl`;

- `name`: the name of the inversions that
  [`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  finds with the pattern, such as `Dbl b c A`;

- `pattern`: the pattern with its flanks, such as `X b c A Y`;

- `permutation`: an
  [`IRanges::IntegerList`](https://rdrr.io/pkg/IRanges/man/AtomicList-class.html)
  of the position of each range of the window on the *query* genome, in
  *target* order, negative when it has the opposite orientation to the
  flanks, such as `1 4 -2 -3 5` (see
  [`permutationVectorToGBreaks()`](https://oist.github.io/GenomicBreaks/reference/permutationVectorToGBreaks.md));

- `rearrangements`: the smallest number of rearrangements that produce
  the pattern;

- `inversions`: an
  [`IRanges::CharacterList`](https://rdrr.io/pkg/IRanges/man/AtomicList-class.html)
  of the central ranges that each inversion of the pattern spans on the
  *target* genome, from its first to its last breakpoint, such as `A-B`
  and `B-C` for `X b c A Y` (see the section *Overlapping inversions* of
  [`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)).

## Details

A pattern is the order and orientation of the ranges of a window on the
*query* genome, read in the direction of its flanks. The flanks, `X` and
`Y`, are first and last; the rearranged ranges between them are called
`A`, `B`, `C`... in *target* order, and are in lower case when they have
the opposite orientation to the flanks. All the junctions of a window
are breakpoints: colinear neighbours are coalesced first (see
[`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md)).
Each pattern has two readings, one for each strand of the *query* genome
on which the flanks can be.

- `Inv`, inversion: `X a Y`.

- `Twi`, twin inversions: `X a b Y`, two neighbouring inversions that
  may share a breakpoint.

- `Dbl`, two overlapping inversions: `X b c A Y` (`A B C`, then `b a C`,
  then `b c A`) and `X C a b Y` (`A B C`, then `A c b`, then `C a b`).
  With flanks on the opposite strand, the same central ranges need three
  inversions.

- `Tpl`, three overlapping inversions: 26 patterns of 4 or 5 central
  ranges, enumerated by `data-raw/StructuralVariantPatterns.R`, which:

  1.  need exactly three inversions;

  2.  can not be explained by two rearrangements when a transposition of
      a segment, inverted or not, counts as one rearrangement, like an
      inversion;

  3.  do not split into independent rearrangements;

  4.  have their three inversions linked by partial overlaps in every
      shortest series of inversions that makes them: at least two of the
      three pairs of inversions overlap partially (they are neither
      disjoint nor nested).

  8 patterns have 4 central ranges (5 junctions for the 6 breakpoints of
  3 inversions, so that two inversions share a breakpoint) and 18 have 5
  (one breakpoint per junction). No pattern of 3 central ranges
  qualifies: those that need three inversions can also be explained by
  one inversion and one transposition, except `X a b c Y`, which is
  three separate inversions.

Transpositions are found by two other patterns, which are not windows of
consecutive ranges (see the section *Transpositions* of
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)).

## Note

The patterns depend on modelling choices. A transposition counts as one
rearrangement, like an inversion: if it counted as two, as in models
that count the cuts and joins of the DNA, some windows of 4 central
ranges would be explained equally well by one inversion and one
transposition. The shortest series of inversions are not required to
keep together the ranges that are consecutive in both genomes, and most
of the windows contain such ranges.

## See also

Other Structural variants:
[`StructuralVariants`](https://oist.github.io/GenomicBreaks/reference/StructuralVariants.md),
[`breakpointsInInversions()`](https://oist.github.io/GenomicBreaks/reference/breakpointsInInversions.md),
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md),
[`findWindows()`](https://oist.github.io/GenomicBreaks/reference/findWindows.md),
[`flagPairs()`](https://oist.github.io/GenomicBreaks/reference/flagPairs.md),
[`highlightRegions()`](https://oist.github.io/GenomicBreaks/reference/highlightRegions.md),
[`makeParallelPlot()`](https://oist.github.io/GenomicBreaks/reference/makeParallelPlot.md),
[`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md),
[`svTypeOfAlignments()`](https://oist.github.io/GenomicBreaks/reference/svTypeOfAlignments.md),
[`zoomOn()`](https://oist.github.io/GenomicBreaks/reference/zoomOn.md)

## Author

Charles Plessy; Claude Opus 5.5 (Anthropic), prompted by Charles Plessy

## Examples

``` r
p <- structuralVariantPatterns()
p
#> DataFrame with 30 rows and 6 columns
#>         type          name       pattern   permutation rearrangements
#>     <factor>   <character>   <character> <IntegerList>      <integer>
#> 1        Inv         Inv a         X a Y        1,-2,3              1
#> 2        Twi       Twi a b       X a b Y   1,-2,-3,...              2
#> 3        Dbl     Dbl b c A     X b c A Y    1,4,-2,...              2
#> 4        Dbl     Dbl C a b     X C a b Y   1,-3,-4,...              2
#> 5        Tpl   Tpl b c d a   X b c d a Y   1,-5,-2,...              3
#> ...      ...           ...           ...           ...            ...
#> 26       Tpl Tpl D B e a c X D B e a c Y    1,-5,3,...              3
#> 27       Tpl Tpl D b e C A X D b e C A Y    1,6,-3,...              3
#> 28       Tpl Tpl D C A e b X D C A e b Y    1,4,-6,...              3
#> 29       Tpl Tpl E b D A c X E b D A c Y    1,5,-3,...              3
#> 30       Tpl Tpl E C a d B X E C a d B Y    1,-4,6,...              3
#>          inversions
#>     <CharacterList>
#> 1                 A
#> 2               A,B
#> 3           A-B,B-C
#> 4           A-B,B-C
#> 5       A-B,A-D,B-C
#> ...             ...
#> 26      A-C,B-D,C-E
#> 27      A-C,B-E,C-D
#> 28      A-C,B-E,C-D
#> 29      A-D,B-C,C-E
#> 30      A-D,B-C,C-E
table(p$type)
#> 
#> Inv Twi Dbl Tpl 
#>   1   1   2  26 

# The window of one pattern, and the inversions that it contains
gb <- permutationVectorToGBreaks(p$permutation[[which(p$name == "Dbl b c A")]])
gb
#> GBreaks object with 5 ranges and 1 metadata column:
#>       seqnames    ranges strand |         query
#>          <Rle> <IRanges>  <Rle> |     <GRanges>
#>   [1]    chrT1   100-189      + | chrQ1:100-189
#>   [2]    chrT1   200-289      + | chrQ1:400-489
#>   [3]    chrT1   300-389      - | chrQ1:200-289
#>   [4]    chrT1   400-489      - | chrQ1:300-389
#>   [5]    chrT1   500-589      + | chrQ1:500-589
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
findSVs(gb)
#> GBreaks object with 2 ranges and 7 metadata columns:
#>       seqnames    ranges strand |         query     score     type        name
#>          <Rle> <IRanges>  <Rle> |     <GRanges> <integer> <factor> <character>
#>   [1]    chrT1   200-389      - | chrQ1:200-389       190      Inv   Dbl b c A
#>   [2]    chrT1   300-489      - | chrQ1:300-489       190      Inv   Dbl b c A
#>                           tbreaks                     qbreaks     index
#>                     <GRangesList>               <GRangesList> <IRanges>
#>   [1] chrT1:190-199,chrT1:390-399 chrQ1:190-199,chrQ1:390-399       2-4
#>   [2] chrT1:290-299,chrT1:490-499 chrQ1:290-299,chrQ1:490-499       2-4
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
```
