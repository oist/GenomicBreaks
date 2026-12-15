# Find structural variants

Finds the structural variants that explain the order and orientation of
the aligned ranges of a
[`GBreaks`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
object, and reports each of them as one range that covers the rearranged
ranges on each genome, with the regions where its breakpoints can be.

## Usage

``` r
findSVs(gb, tol = Inf)

removeSVs(gb, sv, tol = Inf)

iterateSVs(
  gb,
  tol = Inf,
  maxIterations = 10,
  scales = c(0, 250, 500, 1000, 2000, 4000, 8000)
)
```

## Arguments

- gb:

  A
  [`GBreaks`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
  object, sorted (see
  [`isSorted()`](https://oist.github.io/GenomicBreaks/reference/isSorted.md))
  except for `iterateSVs()`.

- tol:

  Ranges separated by more than `tol` unaligned bases are not considered
  adjacent: the consecutive ranges of a window, on both genomes, and the
  ranges that must be adjacent in a payload region or at a site (see the
  section *Transpositions*). `removeSVs()` and `iterateSVs()` also pass
  it to
  [`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md).

- sv:

  The structural variants found in `gb` by `findSVs()` or
  `iterateSVs()`, or the windows found in `gb` by
  [`findWindows()`](https://oist.github.io/GenomicBreaks/reference/findWindows.md).

- maxIterations:

  Maximal number of iterations at each scale. A warning is issued when
  more structural variants remain to be found after the last one.

- scales:

  Numbers of bases, in increasing order (see the section *Scales*). The
  default is experimental.

## Value

`findSVs()` returns a `GBreaks` object with one range per structural
variant. For an inversion, its *target* range and its `query` range go
from the first to the last breakpoint region on each genome; for a
transposition, they are the moved range. Its strand is the strand of its
rearranged ranges: for an inversion, the strand opposite to its flanks;
for a transposition, the strand of the moved range. Metadata columns:

- `score`: the width of the structural variant on the *target* genome,
  as in the objects returned by
  [`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md);

- `type`: factor, with the levels `Inv`, `Tra` and `Unx`; only
  `iterateSVs()` reports unexplained structural variants (`Unx`);

- `name`: character (see Details);

- `tbreaks`, `qbreaks`:
  [`GenomicRanges::GRangesList`](https://rdrr.io/pkg/GenomicRanges/man/GRangesList-class.html)
  objects of the breakpoint regions on each genome (see the section
  *Breakpoint regions*);

- `index`: an
  [`IRanges::IRanges`](https://rdrr.io/pkg/IRanges/man/IRanges-constructor.html)
  object of the positions of the rearranged ranges in `gb`; the
  inversions of one pattern have the same.

The structural variants are ordered by the position of their first
rearranged range.

`removeSVs()` returns `gb` without the rearranged ranges of the
structural variants, coalesced. For the structural variants of
`iterateSVs(gb)`, the result has the ranges of `metadata(sv)$remaining`.

`iterateSVs()` returns the structural variants of all scales and
iterations, in the order in which they were found, with the columns
`iteration` (counted from 1 at each scale) and `scale` instead of
`index`. At each scale, the unexplained structural variants come first,
with the `iteration` 0 (see the section *Scales*). Its metadata holds
the object that remains after the last iteration
(`metadata(x)$remaining`). The remaining ranges and the unexplained
structural variants are ranges of the coalesced object, which can span
several alignments of `gb`.

## Details

`findSVs()` matches patterns in windows of consecutive ranges on the
*target* genome. A window starts and ends with a *flank*, `X` and `Y`;
the ranges between the flanks are the *rearranged* ranges, called `A`,
`B`, `C`... in *target* order. The pattern of the window is the order of
its ranges on the *query* genome, read in the direction of the flanks,
with each range in upper case when it has the same orientation as the
flanks and in lower case otherwise. For instance, `X a Y` is the pattern
of an inversion: `A` is between `X` and `Y` on both genomes, in the
opposite orientation.

A structural variant is an inversion (`type` `Inv`) or a transposition
(`Tra`). Its `name` is the kind of pattern in which it was found,
followed by the pattern of the rearranged ranges, read in the direction
of its flanks. Its strand is the strand of its rearranged ranges, as for
the ranges of any `GBreaks` object: an inversion is on the strand
opposite to its flanks, and a transposition on the strand of its moved
range, so that plots draw them as they draw the alignments. The patterns
are listed by
[`structuralVariantPatterns()`](https://oist.github.io/GenomicBreaks/reference/structuralVariantPatterns.md),
and structural variants without a pattern are not found; `iterateSVs()`
reports the ranges that it drops as *unexplained* structural variants
(`Unx`, see the section *Scales*):

- `Inv a`: inversion of one range.

- `Twi a b`: twin inversions, two inverted neighbours that may share a
  breakpoint: the junction between them is one breakpoint region, which
  can hold one breakpoint of both inversions or two close breakpoints.

- `Dbl b c A` and `Dbl C a b`: two overlapping inversions.

- `Tpl` and one of 26 patterns: three overlapping inversions.

  Twin, double and triple inversions are resolved: each of their two or
  three inversions is one structural variant of type `Inv`, with its own
  breakpoint regions (see the section *Overlapping inversions*).

- `Tra`: transposition of one range, `Tra A`, or `Tra a` when the moved
  range is also inverted (see the section *Transpositions*). When a
  range is moved over a single range (*target* `X A B Y`, *query*
  `X B A Y`), either of them can be seen as moved: the smaller one is
  reported. When they have the same size, the structural variant covers
  both, and is named `Tra B A`. When the flanks of the two places where
  the moved range is seen are on opposite strands, the moved range has
  the orientation of its flanks at one place and the opposite one at the
  other: the structural variant is named `Tra Aa` (see the section
  *Transpositions*).

`removeSVs()` removes the rearranged ranges of the structural variants
found by `findSVs()`, and coalesces the ranges that become colinear,
which can reveal larger structural variants. It also takes the
structural variants of `iterateSVs()`, which have no `index` column: it
then removes the ranges of `gb` that lie within them on the *target*
genome, which are their rearranged ranges and those of the structural
variants that they contain. This can for instance remove the unexplained
structural variants (`Unx`) from an alignment before plotting it.
`iterateSVs()` coalesces `gb`, then alternates `findSVs()` and
`removeSVs()` until no structural variant is found. The structural
variants of a later iteration can contain those of earlier ones.

## Scales

Alignments that match no pattern, for instance two short alignments from
elsewhere in the same gap, keep larger ranges apart, and hide the
structural variants that these ranges form. With several `scales`,
`iterateSVs()` iterates at each scale in turn: before the iterations of
a scale, the ranges that remain and are narrower than the scale on
either genome are dropped, and the rest is coalesced. A range that is
alone on its sequence on both genomes is not dropped, as it keeps no
ranges apart. Ranges are therefore dropped only once the patterns have
failed to explain them, and the structural variants narrower than a
scale are still found at the lower scales. The `scale` column gives the
scale at which each structural variant was found.

The default scales, 0, 250, 500, 1000, 2000, 4000 and 8000 bases, are
experimental. They were chosen on one alignment of *Oikopleura* genomes
and tested on another: in both, the largest inversions (0.75 to 1 Mb)
were missed at the scale 0 and found at the scales 500 to 4000.
`scales = 0` drops nothing. The scales are numbers of bases: in objects
whose ranges are narrower than 250 bases, such as the examples of this
package, the default drops every range that remains after the scale 0,
except the ranges alone on their sequence on both genomes. Use smaller
scales, or `scales = 0`, for such objects.

Each dropped range is reported as an *unexplained* structural variant,
of type and name `Unx`. Its ranges are those of the dropped range on
each genome, and its strand is the strand of the dropped range, as it
has no flanks. Its breakpoint regions are the bases between the dropped
range and its neighbours on each genome, in the object from which it was
dropped: as that object is coalesced, the genomes differ at each of
these junctions, in a way that no pattern describes. Two neighbours
dropped at the same scale share the region between them, and a range
that is alone on its sequence on one genome has no breakpoint region on
that genome. Its `scale` is the scale at which it was dropped, and its
`iteration` is 0: the ranges are dropped before the first iteration of a
scale. A range that remains because no pattern explains it is dropped
like the others when it is narrower than a later scale, whatever it is:
the remaining object is the one to look at before raising the scales.

## Overlapping inversions

The patterns of twin, double and triple inversions are made of two or
three inversions, each of which is reported. For instance, the *target*
genome `X A B C Y` becomes `X b a C Y` by the inversion of `A B`, then
`X b c A Y` by the inversion of `a C`. On the *target* genome, the first
inversion has its breakpoints at the junctions `X|A` and `B|C`, and the
second one at `A|B` and `C|Y`; on the *query* genome, at `X|b` and
`c|A`, and at `b|c` and `A|Y`.

- The inversions of one pattern have the same `name`, the same strand
  and the same `index`: the rearranged ranges of the pattern.

- On each genome, the range of an inversion goes from its first to its
  last breakpoint region. As the inversions overlap, the ranges of one
  inversion on the two genomes do not hold the same alignments: above,
  the first inversion spans `A B` on the *target* genome and `b c` on
  the *query* genome.

- Each junction of a pattern is a breakpoint of one of its inversions,
  which then has two breakpoint regions on each genome, unless two
  inversions share a breakpoint. The two inversions of `Twi a b` share
  their middle junction, which holds one breakpoint of both, or two
  breakpoints close enough to fall in one region. In the 8 patterns of
  triple inversions with 4 central ranges, five junctions serve six
  breakpoints: one inversion has two regions on each genome, and the two
  others have three regions on one of the genomes, where one of their
  breakpoints is at a junction made by the other, and can be in either
  of the two regions that they have in common.

## Breakpoint regions

Each junction between two ranges of a structural variant that are
neighbours on one genome is a breakpoint. The DNA breakpoint is in the
bases between the two ranges, which
[`GenomicRanges::pgap()`](https://rdrr.io/pkg/IRanges/man/setops-methods.html)
computes, as a range of width zero when the two ranges are adjacent. The
`tbreaks` and `qbreaks` columns hold these regions on the *target* and
the *query* genomes, sorted along each genome:

- For an inversion, they are its two breakpoints (see the section
  *Overlapping inversions* for those that are shared). For a swap of two
  neighbours, they go from the junction with `X` to the junction with
  `Y`.

- For the other transpositions, they are the junctions of the *payload
  region* (`U|A` and `A|V` on the *target* genome, `U|V` on the *query*
  genome) and of the *site* (`X|Y` on the *target* genome, `X|A` and
  `A|Y` on the *query* genome), when seen (see the section
  *Transpositions*).

- For an unexplained structural variant, they are the junctions of the
  dropped range with the previous and the next range on each genome: two
  regions, or fewer when the range is the first or the last of a
  sequence, or farther than `tol` from its neighbour.

With `iterateSVs()`, the breakpoint regions of the structural variants
found after the first iteration are computed once the earlier ones are
removed, and can contain their ranges.

## Transpositions

The word names the change of position of a range between the two
genomes, on one sequence or between sequences, whatever its mechanism.
For instance, two insertions of one transposable element at different
places, one in each genome, can be paired by a one-to-one alignment and
seen as a transposition.

A range `A` that moved between the two genomes is seen at two places:

    Target genome:  X Y . . . U A V
    Query genome:   X A Y . . . U V

- Its *payload region* is three consecutive ranges `U A V` on one
  *target* sequence, such that `U` and `V` are on the same strand and
  would be colinear if `A` were removed.

- Its *site* is two consecutive ranges `X Y` on one *target* sequence,
  on the same strand, such that `A` is between them on the *query*
  genome, and that `X A Y` would be colinear if `A` were on the same
  strand as `X` and `Y`.

The site is the payload region of the *query* genome, and swapping the
genomes exchanges the two. `A` can be on either strand, and on any
sequence. When one genome has no context for `A`, for instance when it
is alone on its sequence, only one of the two places is seen.

When the ranges between the two places of `A` are one range `B`, as
after coalescing, `A` and `B` are *exchanged*: moving `A` over `B` and
moving `B` over `A` explain the same difference between the genomes, and
each of the two ranges is a flank of a place of the other. The smaller
one is then reported as the moved range, the size of a range being the
sum of its widths on the two genomes; the larger one is colinear with
its flanks once the smaller one is removed. Exchanged ranges of the same
size are both reported, as one structural variant (`Tra B A`) when they
are neighbours on both genomes.

More generally, moving `A` from one place to the other and moving the
ranges that lie between its two places the other way explain the same
difference. A moved range that is larger than the ranges between its two
places is therefore not reported: which of them moved is in doubt. It
remains in the object, where it can become colinear with its flanks, or
be exchanged with a single range, once the ranges between its places are
removed. The ranges between the two places are known on the *target*
genome when the site is on the sequence of `A`, and on the *query*
genome when the flanks of the payload region are on the *query* sequence
of `A`.

The name of a transposition compares the strand of the moved range with
the strand of its flanks: `Tra A` when they are the same, `Tra a` when
the moved range is inverted. Whatever its name, a transposition is on
the strand of its moved range. When both places are seen, the flanks of
the payload region and the flanks of the site can be on opposite
strands: the moved range then reads `A` at one place and `a` at the
other, and the transposition is named `Tra Aa`. This happens when
another rearrangement inverted one of the two places, and whenever the
two places are on different sequences that are aligned in opposite
orientations. As the orientation of a sequence such as a contig is
arbitrary, the names of the transpositions between sequences (`Tra A`,
`Tra a` or `Tra Aa`) tell nothing on the orientation of the move, unless
the sequences were oriented.

## Limitations

- The patterns are those of a one-to-one alignment, where no two ranges
  overlap on either genome, such as an alignment reduced with
  `last-split` on both genomes. Two ranges that overlap are not seen as
  neighbours: in a one-to-many or many-to-one alignment, where ranges
  overlap on one genome, they keep apart the pieces of the structural
  variants. `findSVs()`, `iterateSVs()` and
  [`findWindows()`](https://oist.github.io/GenomicBreaks/reference/findWindows.md)
  warn when ranges overlap.

- Colinear neighbours hide the patterns that they are part of: coalesce
  them first with
  [`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md),
  as `iterateSVs()` does.

- The windows whose pattern is not in the list are not found.
  [`findWindows()`](https://oist.github.io/GenomicBreaks/reference/findWindows.md)
  reports the windows of an object whatever their pattern.

- Inversions next to the end of a sequence are not found: as one of
  their flanks is missing, no pattern describes them.
  [`flagPairs()`](https://oist.github.io/GenomicBreaks/reference/flagPairs.md)
  classifies the junctions that remain after `iterateSVs()`.

- The structural variants found in one call can overlap. `removeSVs()`
  removes all their rearranged ranges.

- A transposition tells that a range and its flanks are in different
  orders on the two genomes, not which of them moved. A moved range is
  compared with the ranges between its two places only when both places
  are seen on one sequence: the others are reported whatever their size.
  Read the wide transpositions with care.

## Unstranded ranges (experimental)

Inversions never involve ranges on the `*` strand. Transpositions can:
ranges on the `*` strand are considered adjacent in either direction.
When the moved range or its flanks are on the `*` strand, the name of
the structural variant is `NA`, as the orientation of the moved range
relative to its flanks is unknown: this is the only case where a
structural variant has no name. When orientation is unknown, moving one
range over a segment can not be told apart from moving the segment over
the range, so that more ranges are found to be moved: for instance, with
the *target* genome `X Y U A V` and the *query* genome `X A Y U V`, `Y`
and `U` are found to be moved in addition to `A`. This behaviour may
change in future versions.

## See also

Other Structural variants:
[`StructuralVariants`](https://oist.github.io/GenomicBreaks/reference/StructuralVariants.md),
[`breakpointsInInversions()`](https://oist.github.io/GenomicBreaks/reference/breakpointsInInversions.md),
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
findSVs(exampleInversion)
#> GBreaks object with 1 range and 7 metadata columns:
#>       seqnames    ranges strand |        query     score     type        name
#>          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <factor> <character>
#>   [1]     chrA   210-291      - | chrB:210-291        82      Inv       Inv a
#>                         tbreaks                   qbreaks     index
#>                   <GRangesList>             <GRangesList> <IRanges>
#>   [1] chrA:191-209,chrA:292-300 chrB:191-209,chrB:292-300         2
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
# The same, with the flanks on the minus strand of the query genome: the
# inverted range, and the inversion, are on the plus strand.
findSVs(reverse(exampleInversion, query = TRUE))
#> GBreaks object with 1 range and 7 metadata columns:
#>       seqnames    ranges strand |        query     score     type        name
#>          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <factor> <character>
#>   [1]     chrA   210-291      + | chrB:310-391        82      Inv       Inv a
#>                         tbreaks                   qbreaks     index
#>                   <GRangesList>             <GRangesList> <IRanges>
#>   [1] chrA:191-209,chrA:292-300 chrB:301-309,chrB:392-410         2
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
findSVs(exampleDoubleInversion1)
#> GBreaks object with 2 ranges and 7 metadata columns:
#>       seqnames    ranges strand |        query     score     type        name
#>          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <factor> <character>
#>   [1]     chrA   200-390      - | chrB:200-390       191      Inv   Dbl b c A
#>   [2]     chrA   300-490      - | chrB:300-490       191      Inv   Dbl b c A
#>                         tbreaks                   qbreaks     index
#>                   <GRangesList>             <GRangesList> <IRanges>
#>   [1] chrA:191-199,chrA:391-399 chrB:191-199,chrB:391-399       2-4
#>   [2] chrA:291-299,chrA:491-499 chrB:291-299,chrB:491-499       2-4
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
findSVs(exampleTranslocation)
#> GBreaks object with 1 range and 7 metadata columns:
#>       seqnames    ranges strand |        query     score     type        name
#>          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <factor> <character>
#>   [1]     chrA   201-300      + | chrC:201-300       100      Tra       Tra A
#>                         tbreaks       qbreaks     index
#>                   <GRangesList> <GRangesList> <IRanges>
#>   [1] chrA:201-200,chrA:301-300  chrB:201-300         2
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
# A range moved along one sequence (target: X Y U A V; query: X A Y U V)
findSVs(permutationVectorToGBreaks(c(1, 3, 4, 2, 5)))
#> GBreaks object with 1 range and 7 metadata columns:
#>       seqnames    ranges strand |         query     score     type        name
#>          <Rle> <IRanges>  <Rle> |     <GRanges> <integer> <factor> <character>
#>   [1]    chrT1   400-489      + | chrQ1:200-289        90      Tra       Tra A
#>                                         tbreaks
#>                                   <GRangesList>
#>   [1] chrT1:190-199,chrT1:390-399,chrT1:490-499
#>                                         qbreaks     index
#>                                   <GRangesList> <IRanges>
#>   [1] chrQ1:190-199,chrQ1:290-299,chrQ1:490-499         4
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
# Coalescing Y and U leaves A and the merged range exchanged: the smaller
# one is reported as moved.
findSVs(coalesce_contigs(permutationVectorToGBreaks(c(1, 3, 4, 2, 5))))
#> GBreaks object with 1 range and 7 metadata columns:
#>       seqnames    ranges strand |         query     score     type        name
#>          <Rle> <IRanges>  <Rle> |     <GRanges> <integer> <factor> <character>
#>   [1]    chrT1   400-489      + | chrQ1:200-289        90      Tra       Tra A
#>                                         tbreaks
#>                                   <GRangesList>
#>   [1] chrT1:190-199,chrT1:390-399,chrT1:490-499
#>                                         qbreaks     index
#>                                   <GRangesList> <IRanges>
#>   [1] chrQ1:190-199,chrQ1:290-299,chrQ1:490-499         3
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
# Two exchanged neighbours of the same size are one structural variant.
findSVs(permutationVectorToGBreaks(c(1, 3, 2, 4)))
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
# Moves seen at one place only: the moved range is alone on its query
# sequence, so that only its payload region is seen, or in the swapped
# object, only its site.
findSVs(exampleTranslocation)$tbreaks
#> GRangesList object of length 1:
#> [[1]]
#> GRanges object with 2 ranges and 0 metadata columns:
#>       seqnames    ranges strand
#>          <Rle> <IRanges>  <Rle>
#>   [1]     chrA   201-200      *
#>   [2]     chrA   301-300      *
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
#> 
findSVs(swap(exampleTranslocation, sort = TRUE))$tbreaks
#> GRangesList object of length 1:
#> [[1]]
#> GRanges object with 1 range and 0 metadata columns:
#>       seqnames    ranges strand
#>          <Rle> <IRanges>  <Rle>
#>   [1]     chrB   201-300      *
#>   -------
#>   seqinfo: 2 sequences from an unspecified genome
#> 

# Breakpoint regions
sv <- findSVs(exampleInversion)
sv$tbreaks
#> GRangesList object of length 1:
#> [[1]]
#> GRanges object with 2 ranges and 0 metadata columns:
#>       seqnames    ranges strand
#>          <Rle> <IRanges>  <Rle>
#>   [1]     chrA   191-209      *
#>   [2]     chrA   292-300      *
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
#> 
range(sv$tbreaks)
#> GRangesList object of length 1:
#> [[1]]
#> GRanges object with 1 range and 0 metadata columns:
#>       seqnames    ranges strand
#>          <Rle> <IRanges>  <Rle>
#>   [1]     chrA   191-300      *
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
#> 

# Nested inversions are found one after the other.
sv <- findSVs(exampleNestedInversions)
removeSVs(exampleNestedInversions, sv)
#> GBreaks object with 3 ranges and 2 metadata columns:
#>       seqnames    ranges strand |        query     score
#>          <Rle> <IRanges>  <Rle> |    <GRanges> <integer>
#>   [1]     chrA   100-190      + | chrA:100-190        91
#>   [2]     chrA   200-490      - | chrA:200-490       291
#>   [3]     chrA   500-590      + | chrA:500-590        91
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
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
# The score is the width on the target genome: the widest first
sv[order(score(sv), decreasing = TRUE)]
#> GBreaks object with 2 ranges and 8 metadata columns:
#>       seqnames    ranges strand |        query     score     type        name
#>          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <factor> <character>
#>   [1]     chrA   200-490      - | chrA:200-490       291      Inv       Inv a
#>   [2]     chrA   300-390      + | chrA:300-390        91      Inv       Inv a
#>                         tbreaks                   qbreaks iteration     scale
#>                   <GRangesList>             <GRangesList> <integer> <numeric>
#>   [1] chrA:191-199,chrA:491-499 chrA:191-199,chrA:491-499         2         0
#>   [2] chrA:291-299,chrA:391-399 chrA:291-299,chrA:391-399         1         0
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome

# Scales: two short alignments that match no pattern keep the two halves
# of an inversion apart.
gb <- permutationVectorToGBreaks(c(1, -3, 5, 6, -2, 4), qsplit = c(4, 1, 1))
gb[3:4]       <- resize(gb[3:4], 20)
gb$query[3:4] <- resize(gb$query[3:4], 20)
gb
#> GBreaks object with 6 ranges and 1 metadata column:
#>       seqnames    ranges strand |         query
#>          <Rle> <IRanges>  <Rle> |     <GRanges>
#>   [1]    chrT1   100-189      + | chrQ1:100-189
#>   [2]    chrT1   200-289      - | chrQ1:300-389
#>   [3]    chrT1   300-319      + | chrQ2:100-119
#>   [4]    chrT1   400-419      + | chrQ3:100-119
#>   [5]    chrT1   500-589      - | chrQ1:200-289
#>   [6]    chrT1   600-689      + | chrQ1:400-489
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
# Nothing is found at the scale 0.
iterateSVs(gb, scales = 0)
#> GBreaks object with 0 ranges and 8 metadata columns:
#>    seqnames    ranges strand |     query     score     type        name
#>       <Rle> <IRanges>  <Rle> | <GRanges> <integer> <factor> <character>
#>          tbreaks       qbreaks iteration     scale
#>    <GRangesList> <GRangesList> <integer> <numeric>
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
# At scale 50, they are dropped and reported as unexplained (Unx), with
# the regions between them and their neighbours.  The default scales, of
# 250 bases and more, would drop all the ranges of this example.
sv <- iterateSVs(gb, scales = c(0, 50))
sv
#> GBreaks object with 3 ranges and 8 metadata columns:
#>       seqnames    ranges strand |         query     score     type        name
#>          <Rle> <IRanges>  <Rle> |     <GRanges> <integer> <factor> <character>
#>   [1]    chrT1   300-319      + | chrQ2:100-119        20      Unx         Unx
#>   [2]    chrT1   400-419      + | chrQ3:100-119        20      Unx         Unx
#>   [3]    chrT1   200-589      - | chrQ1:200-389       390      Inv       Inv a
#>                           tbreaks                     qbreaks iteration
#>                     <GRangesList>               <GRangesList> <integer>
#>   [1] chrT1:290-299,chrT1:320-399                                     0
#>   [2] chrT1:320-399,chrT1:420-499                                     0
#>   [3] chrT1:190-199,chrT1:590-599 chrQ1:190-199,chrQ1:390-399         1
#>           scale
#>       <numeric>
#>   [1]        50
#>   [2]        50
#>   [3]        50
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
sv$tbreaks[sv$type == "Unx"]
#> GRangesList object of length 2:
#> [[1]]
#> GRanges object with 2 ranges and 0 metadata columns:
#>       seqnames    ranges strand
#>          <Rle> <IRanges>  <Rle>
#>   [1]    chrT1   290-299      *
#>   [2]    chrT1   320-399      *
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
#> 
#> [[2]]
#> GRanges object with 2 ranges and 0 metadata columns:
#>       seqnames    ranges strand
#>          <Rle> <IRanges>  <Rle>
#>   [1]    chrT1   320-399      *
#>   [2]    chrT1   420-499      *
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
#> 
# The alignment without them, for instance to plot it
removeSVs(gb, sv[sv$type == "Unx"])
#> GBreaks object with 3 ranges and 2 metadata columns:
#>       seqnames    ranges strand |         query     score
#>          <Rle> <IRanges>  <Rle> |     <GRanges> <integer>
#>   [1]    chrT1   100-189      + | chrQ1:100-189        90
#>   [2]    chrT1   200-589      - | chrQ1:200-389       390
#>   [3]    chrT1   600-689      + | chrQ1:400-489        90
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
```
