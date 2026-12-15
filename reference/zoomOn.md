# Zoom on a region of a pairwise alignment

Subsets a
[`GBreaks`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
object to the alignments that lie in a region of both genomes, such as a
structural variant found by
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
and its surroundings, and cuts them at the borders of the region. The
result can be given to the plot functions, to look at a structural
variant in the object in which it was found, or in the alignments before
they were coalesced.

## Usage

``` r
zoomOn(gb, region, expand = 1)
```

## Arguments

- gb:

  A
  [`GBreaks`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
  object.

- region:

  A `GBreaks` object, such as one or several structural variants found
  by
  [`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  or
  [`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md).

- expand:

  Width added on each side of the region, as a multiple of its width on
  each genome.

## Value

A `GBreaks` object, sorted, with the parts of the alignments of `gb`
that are in the region.

## Details

The region is given by a `GBreaks` object: its *target* range and its
*query* range, each extended on both sides by `expand` times its width.
When `region` has several ranges, such as several structural variants,
they are merged with
[`range()`](https://oist.github.io/GenomicBreaks/reference/range.md):
the region goes from the first to the last base that they cover on each
genome. They must be on one pair of sequences. The sequence names of the
region must be those of `gb` on each genome, which can differ between
the two genomes: `zoomOn()` warns when one of them is not a sequence of
`gb`, as nothing can then be in the region. On a plot of the *query*
coordinates against the *target* coordinates, the region is a rectangle,
and `zoomOn()` crops the plot to it: an alignment is kept when part of
it is in the region on both genomes, and only that part is kept.

Alignments are cut as if they had no gaps: a cut at a given fraction of
the *target* range cuts the *query* range at the same fraction, from its
start on the plus strand and from its end on the minus strand. The
`score`, if any, is scaled to the fraction that is kept, as in
[`slidingWindow()`](https://oist.github.io/GenomicBreaks/reference/slidingWindow.md);
the other metadata columns are those of the uncut alignments.

The flanks of an inversion are next to it on both genomes, so the region
shows them. The flanks of a moved range are elsewhere on one of the
genomes: the region of a transposition shows them only when the two
places of the moved range are close enough to be in it.

## Unstranded ranges (experimental)

The orientation of an alignment on the `*` strand is unknown: its
*target* and *query* ranges are cut independently, each at the borders
of the region on its genome.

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
[`structuralVariantPatterns()`](https://oist.github.io/GenomicBreaks/reference/structuralVariantPatterns.md),
[`svTypeOfAlignments()`](https://oist.github.io/GenomicBreaks/reference/svTypeOfAlignments.md)

Other modifier functions:
[`bridgeRegions()`](https://oist.github.io/GenomicBreaks/reference/bridgeRegions.md),
[`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md),
[`forceSeqLengths()`](https://oist.github.io/GenomicBreaks/reference/forceSeqLengths.md),
[`guessSeqLengths()`](https://oist.github.io/GenomicBreaks/reference/guessSeqLengths.md),
[`keepLinked()`](https://oist.github.io/GenomicBreaks/reference/keepLinked.md),
[`keepLongestPair()`](https://oist.github.io/GenomicBreaks/reference/keepLongestPair.md),
[`matchPairs()`](https://oist.github.io/GenomicBreaks/reference/matchPairs.md),
[`mergeSeqLevels()`](https://oist.github.io/GenomicBreaks/reference/mergeSeqLevels.md),
[`reverse()`](https://oist.github.io/GenomicBreaks/reference/reverse.md),
[`splitSeqLevel()`](https://oist.github.io/GenomicBreaks/reference/splitSeqLevel.md),
[`swap()`](https://oist.github.io/GenomicBreaks/reference/swap.md)

## Author

Claude Fable 5.2 (Anthropic), prompted by Charles Plessy

## Examples

``` r
sv <- findSVs(exampleInversion)
# The inversion with part of its flanks
zoomOn(exampleInversion, sv, expand = 0.5)
#> GBreaks object with 3 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   169-190      + | chrB:169-190
#>   [2]     chrA   210-291      - | chrB:210-291
#>   [3]     chrA   301-332      + | chrB:301-332
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
zoomOn(exampleInversion, sv, expand = 0.5) |> plotApairOfChrs()

# The inverted range only
zoomOn(exampleInversion, sv, expand = 0)
#> GBreaks object with 1 range and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   210-291      - | chrB:210-291
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome

# A structural variant found after removing another one, in the original
# object
sv <- iterateSVs(exampleNestedInversions)
sv
#> GBreaks object with 2 ranges and 8 metadata columns:
#>       seqnames    ranges strand |        query     score     type        name
#>          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <factor> <character>
#>   [1]     chrA   300-390      + | chrA:300-390        91      Inv       Inv a
#>   [2]     chrA   200-490      - | chrA:200-490       291      Inv       Inv a
#>                         tbreaks                   qbreaks iteration     scale
#>                   <GRangesList>             <GRangesList> <integer> <numeric>
#>   [1] chrA:291-299,chrA:391-399 chrA:291-299,chrA:391-399         1         0
#>   [2] chrA:191-199,chrA:491-499 chrA:191-199,chrA:491-499         2         0
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
zoomOn(exampleNestedInversions, sv[2], expand = 0.1)
#> GBreaks object with 5 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   170-190      + | chrA:170-190
#>   [2]     chrA   200-290      - | chrA:400-490
#>   [3]     chrA   300-390      + | chrA:300-390
#>   [4]     chrA   400-490      - | chrA:200-290
#>   [5]     chrA   500-520      + | chrA:500-520
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
# Several structural variants: the region spans them.
zoomOn(exampleNestedInversions, sv, expand = 0.1)
#> GBreaks object with 5 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   170-190      + | chrA:170-190
#>   [2]     chrA   200-290      - | chrA:400-490
#>   [3]     chrA   300-390      + | chrA:300-390
#>   [4]     chrA   400-490      - | chrA:200-290
#>   [5]     chrA   500-520      + | chrA:500-520
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
```
