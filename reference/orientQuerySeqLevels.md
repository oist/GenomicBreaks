# Orientation of *query* sequences relative to *target*

Computes which sequence levels of the *query* genome would need to be
reverse-complemented so that their alignments run along the diagonal of
a pairwise plot.

## Usage

``` r
orientQuerySeqLevels(gb)
```

## Arguments

- gb:

  A
  [`GBreaks`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
  object.

## Value

Returns a named integer vector with one element per sequence level in
use in the *query* genome, in the order of the sequence levels: `-1` for
the sequences that would need to be reverse-complemented, and `1` for
the others.

## Details

For each *query* sequence level, the function computes the covariance of
the *target* and *query* coordinates of the aligned bases, as a sum over
the bases rather than a mean, separately with each *target* sequence
level, and adds the results. A negative sum means that the *query*
coordinates decrease when the *target* coordinates increase. Each
alignment is approximated as a straight segment between the corners of
its ranges, so that the sum is the one of
`w * (t - mean_t) * (q - mean_q) + s * w^2 * v / 12` over the
alignments, where `w` and `v` are the widths of the *target* and *query*
ranges, `t` and `q` are their midpoints, `mean_t` and `mean_q` are the
means of `t` and `q` weighted by `w` among the alignments to the same
*target* sequence level, and `s` is `1`, `-1` or `0` for the `+`, `-`
and `*` strands. The second term is the covariance within the alignment:
it orients the sequences that have only one alignment, and is negligible
when there are many.

The orientation of the majority of the aligned bases, which is what
`last-dotplot --strands2=1` uses, does not reflect the order of the
alignments when a sequence carries an inversion that is longer than its
flanks. The covariance gives more weight to the bases that are far from
the middle of the pair of sequences, so that such a sequence is oriented
like the regions that flank the inversion, and the inversion is shown as
a reversed segment on the diagonal. For a central inversion between two
flanks of equal length, this holds as long as the inversion covers less
than about 79% of the aligned bases.

The covariances are computed for each pair of *target* and *query*
sequence levels because the short alignments scattered between unrelated
sequences would otherwise have a large influence: their coordinates on a
concatenated *target* genome are far from the mean.

## See also

[`reverse()`](https://oist.github.io/GenomicBreaks/reference/reverse.md)
to reverse-complement the ranges, and
[`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md),
which uses this function to diagonalise its plots.

Other seqlevel functions:
[`orderQuerySeqLevels()`](https://oist.github.io/GenomicBreaks/reference/orderQuerySeqLevels.md)

## Author

Claude Opus 5.5 (Anthropic), prompted by Charles Plessy

## Examples

``` r
# A large inversion seen from the reverse strand: most of the aligned
# bases are on the plus strand, but the flanks are on the minus strand.
gb <- permutationVectorToGBreaks(c(-5, 2, 3, 4, -1))
gb
#> GBreaks object with 5 ranges and 1 metadata column:
#>       seqnames    ranges strand |         query
#>          <Rle> <IRanges>  <Rle> |     <GRanges>
#>   [1]    chrT1   100-189      - | chrQ1:500-589
#>   [2]    chrT1   200-289      + | chrQ1:200-289
#>   [3]    chrT1   300-389      + | chrQ1:300-389
#>   [4]    chrT1   400-489      + | chrQ1:400-489
#>   [5]    chrT1   500-589      - | chrQ1:100-189
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
orientQuerySeqLevels(gb)
#> chrQ1 
#>    -1 

# After reverse-complementing the query, the flanks are on the plus strand.
reverse(gb, query = TRUE)
#> GBreaks object with 5 ranges and 1 metadata column:
#>       seqnames    ranges strand |         query
#>          <Rle> <IRanges>  <Rle> |     <GRanges>
#>   [1]    chrT1   100-189      + |  chrQ1:12-101
#>   [2]    chrT1   200-289      - | chrQ1:312-401
#>   [3]    chrT1   300-389      - | chrQ1:212-301
#>   [4]    chrT1   400-489      - | chrQ1:112-201
#>   [5]    chrT1   500-589      + | chrQ1:412-501
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
orientQuerySeqLevels(reverse(gb, query = TRUE))
#> chrQ1 
#>     1 
```
