# Structural Variants

## Structural Variants

The
[`GBreaks()`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
objects here are provided as *lazy data* and by convention their name
always start with `example`.

### Colinearity

#### Definition

We define *structural variants* as patterns of interruption of the
colinearity between genomes.

Colinearity is a property of pairs of mapped regions.

``` r

plotApairOfChrs(exampleColinear, main = "Two colinear regions")
```

![](StructuralVariants_files/figure-html/colinearRegions_pair-1.png)

Regions that mapped on reverse strands **and** in reverse order are also
colinear.

``` r

plotApairOfChrs(reverse(exampleColinear), main = "Two colinear regions on different strands")
```

![](StructuralVariants_files/figure-html/colinearRegions_pair_minus_strand-1.png)

Regions that are only in reverse order, or only mapped on opposite
strands **are not colinear**.

``` r

plotApairOfChrs(exampleNotColinear, main = "Same strand but not colinear")
```

![](StructuralVariants_files/figure-html/notColinearRegions_pair-1.png)

``` r

plotApairOfChrs(reverse(exampleNotColinear), main = "Both on opposite strand but not colinear")
```

![](StructuralVariants_files/figure-html/notColinearRegions_pair-2.png)

In this example, the syntenic chromosomes are called `chrA` and `chrB`,
but the names do not matter.

#### Technical details

[`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md)
merges each run of colinear ranges into one range, so that the ranges
that it returns show which ranges are colinear, and
[`bridgeRegions()`](https://oist.github.io/GenomicBreaks/reference/bridgeRegions.md)
maps the unaligned regions between colinear ranges.

``` r

coalesce_contigs(exampleColinear)
```

    ## GBreaks object with 1 range and 2 metadata columns:
    ##       seqnames    ranges strand |        query     score
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer>
    ##   [1]     chrA   100-300      + | chrB:100-300       201
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

coalesce_contigs(reverse(exampleColinear) |> sort(ignore.strand = TRUE))
```

    ## GBreaks object with 1 range and 2 metadata columns:
    ##       seqnames    ranges strand |        query     score
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer>
    ##   [1]     chrA   301-501      - | chrB:100-300       201
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

bridgeRegions(exampleColinear)
```

    ## GBreaks object with 1 range and 1 metadata column:
    ##       seqnames    ranges strand |        query
    ##          <Rle> <IRanges>  <Rle> |    <GRanges>
    ##   [1]     chrA   151-250      * | chrB:151-250
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

# Note the tolerance window: the ranges are separated by 100 unaligned bases
coalesce_contigs(exampleColinear, tol = 100)
```

    ## GBreaks object with 1 range and 2 metadata columns:
    ##       seqnames    ranges strand |        query     score
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer>
    ##   [1]     chrA   100-300      + | chrB:100-300       201
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

coalesce_contigs(exampleColinear, tol = 99)
```

    ## GBreaks object with 2 ranges and 2 metadata columns:
    ##       seqnames    ranges strand |        query     score
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer>
    ##   [1]     chrA   100-150      + | chrB:100-150        51
    ##   [2]     chrA   251-300      + | chrB:251-300        50
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

# Strandless mappings can also be colinear
library("plyranges") |> suppressPackageStartupMessages()
exampleColinear |> mutate(strand = "*") |> coalesce_contigs()
```

    ## GBreaks object with 1 range and 2 metadata columns:
    ##       seqnames    ranges strand |        query     score
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer>
    ##   [1]     chrA   100-300      * | chrB:100-300       201
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

coalesce_contigs(exampleNotColinear)
```

    ## GBreaks object with 2 ranges and 2 metadata columns:
    ##       seqnames    ranges strand |        query     score
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer>
    ##   [1]     chrA   100-150      + | chrB:201-251        51
    ##   [2]     chrA   251-300      + |  chrB:50-100        50
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

To make some sanity checks against the functions that find structural
variants, there is also an object containing three colinear mappings.

``` r

coalesce_contigs(exampleColinear3)
```

    ## GBreaks object with 1 range and 2 metadata columns:
    ##       seqnames    ranges strand |        query     score
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer>
    ##   [1]     chrA   100-400      + | chrB:100-400       301
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

#### Limitation

At the moment we can not study the structural variants that are entirely
contained in an aligned region, for instance an indel represented as an
alignment gap.

### Inversions

#### Trivial inversions

Trivial inversions are triplets of mapped regions that would be colinear
if the strand of the second one were reversed.
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
reports each of them as a structural variant of type `Inv`, on the
inverted range.

``` r

findSVs(exampleInversion)
```

    ## GBreaks object with 1 range and 7 metadata columns:
    ##       seqnames    ranges strand |        query     score     type        name
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <factor> <character>
    ##   [1]     chrA   210-291      - | chrB:210-291        82      Inv       Inv a
    ##                         tbreaks                   qbreaks     index
    ##                   <GRangesList>             <GRangesList> <IRanges>
    ##   [1] chrA:191-209,chrA:292-300 chrB:191-209,chrB:292-300         2
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

plotApairOfChrs(exampleInversion, main = "An inverted region flanked by colinear regions")
```

![](StructuralVariants_files/figure-html/inversions-1.png)

``` r

plotApairOfChrs(reverse(exampleInversion), main = "An inverted region flanked by colinear regions (opposite strands)")
```

![](StructuralVariants_files/figure-html/inversions-2.png)

``` r

# Removing the inversion restores colinearity
exampleInversion[-2] |> coalesce_contigs()
```

    ## GBreaks object with 1 range and 2 metadata columns:
    ##       seqnames    ranges strand |        query     score
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer>
    ##   [1]     chrA   100-400      + | chrB:100-400       301
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

# Flipping the inversion restores colinearity
exampleInversion |> mutate(strand = "+") |> coalesce_contigs()
```

    ## GBreaks object with 1 range and 2 metadata columns:
    ##       seqnames    ranges strand |        query     score
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer>
    ##   [1]     chrA   100-400      + | chrB:100-400       301
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

# Note the tolerance window
findSVs(exampleInversion, tol = 10)
```

    ## GBreaks object with 0 ranges and 7 metadata columns:
    ##    seqnames    ranges strand |     query     score     type        name
    ##       <Rle> <IRanges>  <Rle> | <GRanges> <integer> <factor> <character>
    ##          tbreaks       qbreaks     index
    ##    <GRangesList> <GRangesList> <IRanges>
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

#### Double inversions

Double inversions are the result of two overlapping trivial inversions.
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
reports the two inversions, each with its pair of breakpoints, and names
them after the pattern in which it found them (`Dbl b c A` or
`Dbl C a b`, see
[`?structuralVariantPatterns`](https://oist.github.io/GenomicBreaks/reference/structuralVariantPatterns.md)).

Here we construct a double inversion in 3 steps:

1.  First, we start from 5 collinear ranges,
2.  then we invert ranges 2 and 3,
3.  then we invert ranges 3 an 4 (of step 2).

show a triplet resulting from a double inversion, flanked by two regions
that did not move.

``` r

exampleColinear5 |> plotApairOfChrs(main = "5 collinear ranges")
```

![](StructuralVariants_files/figure-html/doubleInversions-1.png)

``` r

exampleInversion5uncollapsed |> plotApairOfChrs(main = "Invert ranges 2 and 3")
```

![](StructuralVariants_files/figure-html/doubleInversions-2.png)

``` r

exampleDoubleInversion1 |> plotApairOfChrs(main = "Invert ranges 3 and 4 of the previous step")
```

![](StructuralVariants_files/figure-html/doubleInversions-3.png)

Same story but showing coalesced alignments.

``` r

exampleColinear5 |> coalesce_contigs() |> plotApairOfChrs()
```

![](StructuralVariants_files/figure-html/doubleInversions2-1.png)

``` r

exampleInversion5uncollapsed |> coalesce_contigs() |> plotApairOfChrs()
```

![](StructuralVariants_files/figure-html/doubleInversions2-2.png)

``` r

exampleDoubleInversion1 |> coalesce_contigs() |> plotApairOfChrs()
```

![](StructuralVariants_files/figure-html/doubleInversions2-3.png)

``` r

exampleDoubleInversion1 |> findSVs()
```

    ## GBreaks object with 2 ranges and 7 metadata columns:
    ##       seqnames    ranges strand |        query     score     type        name
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <factor> <character>
    ##   [1]     chrA   200-390      - | chrB:200-390       191      Inv   Dbl b c A
    ##   [2]     chrA   300-490      - | chrB:300-490       191      Inv   Dbl b c A
    ##                         tbreaks                   qbreaks     index
    ##                   <GRangesList>             <GRangesList> <IRanges>
    ##   [1] chrA:191-199,chrA:391-399 chrB:191-199,chrB:391-399       2-4
    ##   [2] chrA:291-299,chrA:491-499 chrB:291-299,chrB:491-499       2-4
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

Given the double inversion example above, but not its history, we can
deduce the coordinates of the inversions (pairs of breakpoints), but not
the order in which they took place.

#### Nested inversions

[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
only detects the simplest cases. In order to detect nested inversions,
the inner ones have to be removed, which
[`removeSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
does, and
[`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
repeats.

``` r

exampleNestedInversions |> plotApairOfChrs()
```

![](StructuralVariants_files/figure-html/nestedInversions-1.png)

``` r

(sv <- exampleNestedInversions |> findSVs())
```

    ## GBreaks object with 1 range and 7 metadata columns:
    ##       seqnames    ranges strand |        query     score     type        name
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <factor> <character>
    ##   [1]     chrA   300-390      + | chrA:300-390        91      Inv       Inv a
    ##                         tbreaks                   qbreaks     index
    ##                   <GRangesList>             <GRangesList> <IRanges>
    ##   [1] chrA:291-299,chrA:391-399 chrA:291-299,chrA:391-399         3
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

(removed <- exampleNestedInversions |> removeSVs(sv))
```

    ## GBreaks object with 3 ranges and 2 metadata columns:
    ##       seqnames    ranges strand |        query     score
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer>
    ##   [1]     chrA   100-190      + | chrA:100-190        91
    ##   [2]     chrA   200-490      - | chrA:200-490       291
    ##   [3]     chrA   500-590      + | chrA:500-590        91
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

removed |> plotApairOfChrs()
```

![](StructuralVariants_files/figure-html/nestedInversions-2.png)

``` r

removed |> findSVs()
```

    ## GBreaks object with 1 range and 7 metadata columns:
    ##       seqnames    ranges strand |        query     score     type        name
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <factor> <character>
    ##   [1]     chrA   200-490      - | chrA:200-490       291      Inv       Inv a
    ##                         tbreaks                   qbreaks     index
    ##                   <GRangesList>             <GRangesList> <IRanges>
    ##   [1] chrA:191-199,chrA:491-499 chrA:191-199,chrA:491-499         2
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

exampleNestedInversions |> iterateSVs()
```

    ## GBreaks object with 2 ranges and 8 metadata columns:
    ##       seqnames    ranges strand |        query     score     type        name
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <factor> <character>
    ##   [1]     chrA   300-390      + | chrA:300-390        91      Inv       Inv a
    ##   [2]     chrA   200-490      - | chrA:200-490       291      Inv       Inv a
    ##                         tbreaks                   qbreaks iteration     scale
    ##                   <GRangesList>             <GRangesList> <integer> <numeric>
    ##   [1] chrA:291-299,chrA:391-399 chrA:291-299,chrA:391-399         1         0
    ##   [2] chrA:191-199,chrA:491-499 chrA:191-199,chrA:491-499         2         0
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

#### Twin inversions

Two inverted regions directly following each other in a way implying
breakpoint reuse.

``` r

exampleTwinInversions |> plotApairOfChrs()
```

![](StructuralVariants_files/figure-html/twinInversions-1.png)

``` r

exampleTwinInversions |> findSVs()
```

    ## GBreaks object with 2 ranges and 7 metadata columns:
    ##       seqnames    ranges strand |        query     score     type        name
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <factor> <character>
    ##   [1]     chrA   200-290      - | chrB:200-290        91      Inv     Twi a b
    ##   [2]     chrA   300-390      - | chrB:300-390        91      Inv     Twi a b
    ##                         tbreaks                   qbreaks     index
    ##                   <GRangesList>             <GRangesList> <IRanges>
    ##   [1] chrA:191-199,chrA:291-299 chrB:191-199,chrB:291-299       2-3
    ##   [2] chrA:291-299,chrA:391-399 chrB:291-299,chrB:391-399       2-3
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

exampleTwinInversions |> reverse() |> plotApairOfChrs()
```

![](StructuralVariants_files/figure-html/twinInversions-2.png)

``` r

exampleTwinInversions |> reverse() |> sort(i=TRUE) |> findSVs()
```

    ## GBreaks object with 2 ranges and 7 metadata columns:
    ##       seqnames    ranges strand |        query     score     type        name
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <factor> <character>
    ##   [1]     chrA   211-301      + | chrB:300-390        91      Inv     Twi a b
    ##   [2]     chrA   311-401      + | chrB:200-290        91      Inv     Twi a b
    ##                         tbreaks                   qbreaks     index
    ##                   <GRangesList>             <GRangesList> <IRanges>
    ##   [1] chrA:202-210,chrA:302-310 chrB:291-299,chrB:391-399       2-3
    ##   [2] chrA:302-310,chrA:402-410 chrB:191-199,chrB:291-299       2-3
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

#### Other inversions from literature

The inversions below were taken from various papers on reversal
estimates and provide a useful benchmark for functions that estimate the
number of inversions separating two genomes, such as the
[`inversionDistance()`](https://oist.github.io/GenomicBreaks/reference/inversionDistance.md)
function.

- Example used in [Garg et
  al. (2019)](https://ieeexplore.ieee.org/abstract/document/8711775). In
  this example, at least five inversions are needed to explain the
  differences between the two genomes. Thus,
  `inversionDistance(exampleInversionGarg2019)` returns `5`:

``` r

exampleInversionGarg2019 |> plotApairOfChrs(main = "Garg et al. (2019)")
```

![](StructuralVariants_files/figure-html/inversionsGarg2019-1.png)

- Example from [Bader et
  al. (2001)](https://link.springer.com/chapter/10.1007/3-540-44634-6_34).
  Here 7 inversions separate the two genomes:

``` r

exampleInversionBader2001 |> plotApairOfChrs(main = "Bader et al. (2001)")
```

![](StructuralVariants_files/figure-html/inversionsBader2001-1.png)

- The two examples below are from the classical paper by [Hannehalli and
  Pevzner (1999)](https://dl.acm.org/doi/abs/10.1145/300515.300516). The
  inversion distance is 8 and 9 reversals, respectively.

``` r

exampleInversionHP1999fig4a |> plotApairOfChrs(main = "Hannehalli and Pevzner (1999) - Figure 4(a)")
```

![](StructuralVariants_files/figure-html/inversionsHP1999-1.png)

``` r

exampleInversionHP1999fig4b |> plotApairOfChrs(main = "Hannehalli and Pevzner (1999) - Figure 4(b)")
```

![](StructuralVariants_files/figure-html/inversionsHP1999-2.png)

- The last two examples come from the very nice book [Mathematics of
  Evolution and Phylogeny](https://academic.oup.com/book/52874). The
  inversion distance is 8 and 13 reversals, respectively.

``` r

exampleInversionBergeron2005a |> plotApairOfChrs(main = "Mathematics of Evolution and Phylogeny (2005) - Section 10.4.2")
```

![](StructuralVariants_files/figure-html/inversionsBergeron2005-1.png)

``` r

exampleInversionBergeron2005b |> plotApairOfChrs(main = "Mathematics of Evolution and Phylogeny (2005) - Figure 10.6")
```

![](StructuralVariants_files/figure-html/inversionsBergeron2005-2.png)

#### The inversion clown.

Find it in your alignments!

``` r

exampleClownInversion |> makeOxfordPlots(col = "strand") + ggplot2::theme_bw()
```

    ## Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
    ## ℹ Please use tidy evaluation idioms with `aes()`.
    ## ℹ See also `vignette("ggplot2-in-packages")` for more information.
    ## ℹ The deprecated feature was likely used in the GenomicBreaks package.
    ##   Please report the issue to the authors.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

    ## Warning: Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
    ## ℹ Please use `linewidth` instead.
    ## ℹ The deprecated feature was likely used in the GenomicBreaks package.
    ##   Please report the issue to the authors.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

![](StructuralVariants_files/figure-html/inversionClown-1.png)

### Transpositions

If a region has moved, but is not an inversion, then it is a
transposition: a change of position of a block, on the same sequence or
on another one, whatever its mechanism. A move between chromosomes is
also called a translocation. A moved range is seen at two places of the
*target* genome: its *payload region*, where it is found on the *target*
genome between two ranges that are adjacent on the *query* genome, and
its *site*, a pair of adjacent ranges between which it is found on the
*query* genome.
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
reports it as a structural variant of type `Tra`, and the junctions of
the places where it is seen in the `tbreaks` and `qbreaks` columns (see
the section *Transpositions* of
[`?findSVs`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)).

``` r

exampleTranslocation |> findSVs()
```

    ## GBreaks object with 1 range and 7 metadata columns:
    ##       seqnames    ranges strand |        query     score     type        name
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <factor> <character>
    ##   [1]     chrA   201-300      + | chrC:201-300       100      Tra       Tra A
    ##                         tbreaks       qbreaks     index
    ##                   <GRangesList> <GRangesList> <IRanges>
    ##   [1] chrA:201-200,chrA:301-300  chrB:201-300         2
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

plotApairOfChrs(exampleTranslocation)
```

![](StructuralVariants_files/figure-html/translocation-1.png)

Here, the moved range is alone on its *query* sequence, so there is no
site: the junctions are those of the payload region. When the genomes
are swapped, there is a site but no payload region.

``` r

exampleTranslocation |> swap(sort = TRUE) |> findSVs()
```

    ## GBreaks object with 1 range and 7 metadata columns:
    ##       seqnames    ranges strand |        query     score     type        name
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <factor> <character>
    ##   [1]     chrC   201-300      + | chrA:201-300       100      Tra       Tra A
    ##             tbreaks                   qbreaks     index
    ##       <GRangesList>             <GRangesList> <IRanges>
    ##   [1]  chrB:201-300 chrA:201-200,chrA:301-300         3
    ##   -------
    ##   seqinfo: 2 sequences from an unspecified genome

It does not matter if the region moved on the minus strand

``` r

exampleTranslocation2 |> findSVs()
```

    ## GBreaks object with 1 range and 7 metadata columns:
    ##       seqnames    ranges strand |        query     score     type        name
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <factor> <character>
    ##   [1]     chrA   201-300      - | chrC:201-300       100      Tra       Tra a
    ##                         tbreaks       qbreaks     index
    ##                   <GRangesList> <GRangesList> <IRanges>
    ##   [1] chrA:201-200,chrA:301-300  chrB:201-300         2
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

plotApairOfChrs(exampleTranslocation2)
```

![](StructuralVariants_files/figure-html/translocationOnMinus-1.png)

When a range moves along a sequence, both places are seen.

``` r

# Target: X Y U A V ; query: X A Y U V
permutationVectorToGBreaks(c(1, 3, 4, 2, 5)) |> findSVs()
```

    ## GBreaks object with 1 range and 7 metadata columns:
    ##       seqnames    ranges strand |         query     score     type        name
    ##          <Rle> <IRanges>  <Rle> |     <GRanges> <integer> <factor> <character>
    ##   [1]    chrT1   400-489      + | chrQ1:200-289        90      Tra       Tra A
    ##                                         tbreaks
    ##                                   <GRangesList>
    ##   [1] chrT1:190-199,chrT1:390-399,chrT1:490-499
    ##                                         qbreaks     index
    ##                                   <GRangesList> <IRanges>
    ##   [1] chrQ1:190-199,chrQ1:290-299,chrQ1:490-499         4
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

### Insertions / Deletions (indels)

NOTE that searching for insertion/deletions make little sense in
one-to-one alignment unless the maximal distance for colinearity is set
to a meaningful value.

``` r

exampleDeletion
```

    ## GBreaks object with 3 ranges and 1 metadata column:
    ##       seqnames    ranges strand |        query
    ##          <Rle> <IRanges>  <Rle> |    <GRanges>
    ##   [1]     chrA   100-200      + | chrB:100-200
    ##   [2]     chrA   201-300      + | chrC:401-500
    ##   [3]     chrA   301-400      + | chrB:201-300
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

plotApairOfChrs(exampleDeletion)
```

![](StructuralVariants_files/figure-html/indels-1.png)

``` r

exampleInsertion
```

    ## GBreaks object with 3 ranges and 1 metadata column:
    ##       seqnames    ranges strand |        query
    ##          <Rle> <IRanges>  <Rle> |    <GRanges>
    ##   [1]     chrA   100-200      + | chrB:100-200
    ##   [2]     chrA   201-300      + | chrB:301-400
    ##   [3]     chrC   401-500      + | chrB:201-300
    ##   -------
    ##   seqinfo: 2 sequences from an unspecified genome

``` r

plotApairOfChrs(exampleInsertion)
```

![](StructuralVariants_files/figure-html/indels-2.png)

### Fun patterns

The examples below produce specific patterns in the 2D line plot.

#### Genomic Breaks

Genomes rearranged in a way that creates a bacterial-like X pattern, but
with a special twist.

``` r

exampleGenomicBreaks |> plotApairOfChrs(main = "Genomic Breaks")
```

![](StructuralVariants_files/figure-html/genomicBreaks-1.png)

``` r

exampleGenomicBreaks |> makeOxfordPlots(col = "strand") + ggplot2::theme_bw()
```

![](StructuralVariants_files/figure-html/genomicBreaks-2.png)

#### Clown

``` r

exampleJustAClown |> plotApairOfChrs(main = "Clown")
```

![](StructuralVariants_files/figure-html/justAClown-1.png)

``` r

exampleJustAClown |> makeOxfordPlots(col = "strand") + ggplot2::theme_bw()
```

![](StructuralVariants_files/figure-html/justAClown-2.png)
