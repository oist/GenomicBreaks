# Keep the alignments that are linked to others

Removes the isolated alignments of a
[`GBreaks`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
object: it keeps the alignments that have neighbours on both genomes,
and the alignments that cover a large part of a sequence. In an Oxford
plot
([`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)),
the isolated alignments are the dots scattered away from the diagonals.

## Usage

``` r
keepLinked(gb, count = 3, distance = 1e+06, tween = 5)
```

## Arguments

- gb:

  A
  [`GBreaks`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
  object.

- count:

  Minimal number of alignments in a group.

- distance:

  Maximal number of bases between two linked alignments, on each genome.

- tween:

  Maximal number of other alignments between two linked alignments, on
  each genome.

## Value

The `GBreaks` object without its isolated alignments. The order of the
other alignments is not changed.

## Details

Two alignments are *linked* when, on the *target* genome and on the
*query* genome, they are on the same sequence, at most `distance` bases
apart, and with at most `tween` other alignments between them. Their
orientation is not considered: an inverted alignment is linked to its
neighbours. The alignments that are linked to each other, directly or
through other alignments, form a group. A group is kept when it has at
least `count` alignments, or when the widths of its alignments sum to at
least half of the length of their *target* sequence or of their *query*
sequence, so that the alignments of short sequences are not lost. The
sequences of unknown length (see
[`forceSeqLengths()`](https://oist.github.io/GenomicBreaks/reference/forceSeqLengths.md))
are not concerned by this second rule.

This is the method of the `maf-linked` program of LAST
(<https://gitlab.com/mcfrith/last>), with the same default values. Its
documentation explains that it removes alignments between non-homologous
insertions of homologous transposons (Frith, 2022). `keepLinked()` was
written from that documentation, not from the code of `maf-linked`, and
was tested to keep the same alignments.

## Note

The other alignments between two alignments are counted on each genome
after sorting the alignments by sequence, start and end. When several
alignments have the same range on a genome, which can happen when the
alignment is not one-to-one, they are sorted like `maf-linked` was
observed to sort them: on the *target* genome by the name of their
*query* sequence and their position on it, and on the *query* genome by
their position in `gb`.

## References

Frith MC (2022). Paleozoic Protein Fossils Illuminate the Evolution of
Vertebrate Genomes and Transposable Elements. *Molecular Biology and
Evolution* 39(4):msac068.
[doi:10.1093/molbev/msac068](https://doi.org/10.1093/molbev/msac068)

## See also

Other modifier functions:
[`bridgeRegions()`](https://oist.github.io/GenomicBreaks/reference/bridgeRegions.md),
[`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md),
[`forceSeqLengths()`](https://oist.github.io/GenomicBreaks/reference/forceSeqLengths.md),
[`guessSeqLengths()`](https://oist.github.io/GenomicBreaks/reference/guessSeqLengths.md),
[`keepLongestPair()`](https://oist.github.io/GenomicBreaks/reference/keepLongestPair.md),
[`matchPairs()`](https://oist.github.io/GenomicBreaks/reference/matchPairs.md),
[`mergeSeqLevels()`](https://oist.github.io/GenomicBreaks/reference/mergeSeqLevels.md),
[`reverse()`](https://oist.github.io/GenomicBreaks/reference/reverse.md),
[`splitSeqLevel()`](https://oist.github.io/GenomicBreaks/reference/splitSeqLevel.md),
[`swap()`](https://oist.github.io/GenomicBreaks/reference/swap.md),
[`zoomOn()`](https://oist.github.io/GenomicBreaks/reference/zoomOn.md)

## Author

Claude Fable 5.2 (Anthropic), prompted by Charles Plessy

## Examples

``` r
# Two alignments between chrA and chrB, and one between chrA and chrC.
exampleTranslocation
#> GBreaks object with 3 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   100-200      + | chrB:100-200
#>   [2]     chrA   201-300      + | chrC:201-300
#>   [3]     chrA   301-400      + | chrB:301-400
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
# The alignment with chrC is isolated.
keepLinked(exampleTranslocation, count = 2)
#> GBreaks object with 2 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   100-200      + | chrB:100-200
#>   [2]     chrA   301-400      + | chrB:301-400
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
# With the default values, groups of two alignments are removed too.
keepLinked(exampleTranslocation)
#> GBreaks object with 0 ranges and 1 metadata column:
#>    seqnames    ranges strand |     query
#>       <Rle> <IRanges>  <Rle> | <GRanges>
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
```
