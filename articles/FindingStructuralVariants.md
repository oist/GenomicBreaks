# Finding structural variants

``` r

library("GenomicBreaks")
```

    ## Loading required package: GenomicRanges

    ## Loading required package: stats4

    ## Loading required package: BiocGenerics

    ## Loading required package: generics

    ## 
    ## Attaching package: 'generics'

    ## The following objects are masked from 'package:base':
    ## 
    ##     as.difftime, as.factor, as.ordered, intersect, is.element, setdiff,
    ##     setequal, union

    ## 
    ## Attaching package: 'BiocGenerics'

    ## The following objects are masked from 'package:stats':
    ## 
    ##     IQR, mad, sd, var, xtabs

    ## The following objects are masked from 'package:base':
    ## 
    ##     anyDuplicated, aperm, append, as.data.frame, basename, cbind,
    ##     colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
    ##     get, grep, grepl, is.unsorted, lapply, Map, mapply, match, mget,
    ##     order, paste, pmax, pmax.int, pmin, pmin.int, Position, rank,
    ##     rbind, Reduce, rownames, sapply, saveRDS, table, tapply, unique,
    ##     unsplit, which.max, which.min

    ## Loading required package: S4Vectors

    ## 
    ## Attaching package: 'S4Vectors'

    ## The following object is masked from 'package:utils':
    ## 
    ##     findMatches

    ## The following objects are masked from 'package:base':
    ## 
    ##     expand.grid, I, unname

    ## Loading required package: IRanges

    ## Loading required package: Seqinfo

## Structural variants as ranges

A `GBreaks` object lists the blocks that align between two genomes:
their coordinates on the *target* genome, and on the *query* genome in
the `query` metadata column. Where the two genomes have the same
organisation, blocks that are neighbours on one genome are neighbours on
the other, in the same relative orientation: they are *colinear*.
Structural variants interrupt colinearity. They result from
*rearrangements*, such as inversions and transpositions, which change
the order or the orientation of blocks; one structural variant can
result from several rearrangements.

The
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
function finds structural variants by matching patterns of blocks, and
reports each of them as one range that covers the blocks that were
rearranged, with the regions where the breakpoints can be. This vignette
explains how the patterns are named, how to read the breakpoint regions,
and how removing structural variants reveals larger ones. The objects
whose names start with `example` are provided with the package (see
[`?StructuralVariants`](https://oist.github.io/GenomicBreaks/reference/StructuralVariants.md)).

### Reading a pattern

``` r

exampleInversion
```

    ## GBreaks object with 3 ranges and 1 metadata column:
    ##       seqnames    ranges strand |        query
    ##          <Rle> <IRanges>  <Rle> |    <GRanges>
    ##   [1]     chrA   100-190      + | chrB:100-190
    ##   [2]     chrA   210-291      - | chrB:210-291
    ##   [3]     chrA   301-400      + | chrB:301-400
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

plotApairOfChrs(exampleInversion, main = "An inversion")
```

![](FindingStructuralVariants_files/figure-html/inversion-1.png)

Three blocks follow each other on the *target* genome. The two outer
ones are the *flanks*, called `X` and `Y`, and the block between them is
called `A`. When more blocks are between the flanks, they are called
`A`, `B`, `C`… in *target* order.

On the *query* genome, `A` is still between `X` and `Y`, but in the
opposite orientation: its strand is `-`, while the flanks are on the `+`
strand. The blocks are written in their order on the *query* genome, in
upper case when they have the same orientation as the flanks and in
lower case otherwise: here, `X a Y`. This is the *pattern* of an
inversion.

### One range per structural variant

``` r

sv <- findSVs(exampleInversion)
sv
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

[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
returns a `GBreaks` object with one range per structural variant:

- its *target* range and its `query` range cover the rearranged block,
  `A`, on each genome;
- its strand is the strand of `A`, `-`, as for any range of a `GBreaks`
  object: an inversion is on the strand opposite to its flanks, so that
  plots draw it as they draw the inverted block;
- `score` is its width on the *target* genome;
- `type` is the kind of structural variant, here an inversion (`Inv`);
- `name` is the kind of pattern followed by the pattern without the
  flanks: `Inv a`;
- `tbreaks` and `qbreaks` hold the breakpoint regions (see below);
- `index` holds the position of the rearranged blocks in the object
  given to
  [`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md).

![Schematic of an inversion as a structural variant: blocks X, A and Y
on the target genome and X, a and Y on the query genome, with the range
of the structural variant covering A on each genome and the breakpoint
regions between the blocks.](sv_anatomy.svg)

Sequences can be assembled in either orientation. When the flanks are on
the minus strand of the *query* genome, the pattern is still read in the
direction of the flanks, which gives the same name, and the structural
variant is on the plus strand, like the inverted block:

``` r

findSVs(reverse(exampleInversion, query = TRUE))
```

    ## GBreaks object with 1 range and 7 metadata columns:
    ##       seqnames    ranges strand |        query     score     type        name
    ##          <Rle> <IRanges>  <Rle> |    <GRanges> <integer> <factor> <character>
    ##   [1]     chrA   210-291      + | chrB:310-391        82      Inv       Inv a
    ##                         tbreaks                   qbreaks     index
    ##                   <GRangesList>             <GRangesList> <IRanges>
    ##   [1] chrA:191-209,chrA:292-300 chrB:301-309,chrB:392-410         2
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

### Types of structural variants

A structural variant is an inversion (`Inv`) or a transposition (`Tra`).
Its name tells in which pattern it was found:

| Type | Names | Pattern | Rearrangements |
|----|----|----|----|
| `Inv` | `Inv a` | Inversion of one block | 1 |
| `Inv` | `Twi a b` | Two neighbouring inversions, which may share a breakpoint | 2 |
| `Inv` | `Dbl b c A`, `Dbl C a b` | Two overlapping inversions | 2 |
| `Inv` | `Tpl` and 26 patterns | Three overlapping inversions (see [`?structuralVariantPatterns`](https://oist.github.io/GenomicBreaks/reference/structuralVariantPatterns.md)) | 3 |
| `Tra` | `Tra A`, `Tra a`, `Tra Aa`, `Tra B A` | Transposition of one block (see *Transpositions* below) | 1 |
| `Unx` | `Unx` | None: a block that [`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md) dropped (see *Iterating at several scales* below) | unknown |

The last column gives the smallest number of rearrangements (inversions
or transpositions) that produce the pattern.
[`structuralVariantPatterns()`](https://oist.github.io/GenomicBreaks/reference/structuralVariantPatterns.md)
lists the patterns of windows, with their flanks:

``` r

patterns <- structuralVariantPatterns()
patterns[patterns$type != "Tpl", c("name", "pattern", "rearrangements", "inversions")]
```

    ## DataFrame with 4 rows and 4 columns
    ##          name     pattern rearrangements      inversions
    ##   <character> <character>      <integer> <CharacterList>
    ## 1       Inv a       X a Y              1               A
    ## 2     Twi a b     X a b Y              2             A,B
    ## 3   Dbl b c A   X b c A Y              2         A-B,B-C
    ## 4   Dbl C a b   X C a b Y              2         A-B,B-C

``` r

head(patterns$pattern[patterns$type == "Tpl"])
```

    ## [1] "X b c d a Y" "X c D B A Y" "X C d B A Y" "X d a b c Y" "X D b C A Y"
    ## [6] "X D B c A Y"

#### Overlapping inversions

Inverting `A B` in `X A B C Y` gives `X b a C Y`, and inverting `a C`
then gives `X b c A Y`: the pattern of two overlapping inversions.

``` r

plotApairOfChrs(exampleDoubleInversion1, main = "Two overlapping inversions")
```

![](FindingStructuralVariants_files/figure-html/doubleInversion-1.png)

``` r

dbl <- findSVs(exampleDoubleInversion1)
dbl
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

[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
reports the two inversions, each with its own breakpoint regions. Both
are named after the pattern, and both have the same `index`: the
rearranged blocks of the pattern, which
[`removeSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
removes together.

In an Oxford plot,
[`highlightRegions()`](https://oist.github.io/GenomicBreaks/reference/highlightRegions.md)
marks the breakpoints of each inversion with a dot, and
[`addAdjacencies()`](https://oist.github.io/GenomicBreaks/reference/addAdjacencies.md)
links each block to the next one on the *query* genome (see *Showing
structural variants in an Oxford plot* below):

``` r

makeOxfordPlots(exampleDoubleInversion1) |>
  highlightRegions(dbl, shape = "none") |>
  addAdjacencies(exampleDoubleInversion1)
```

![](FindingStructuralVariants_files/figure-html/doubleInversionArrows-1.png)

``` r

dbl$tbreaks
```

    ## GRangesList object of length 2:
    ## [[1]]
    ## GRanges object with 2 ranges and 0 metadata columns:
    ##       seqnames    ranges strand
    ##          <Rle> <IRanges>  <Rle>
    ##   [1]     chrA   191-199      *
    ##   [2]     chrA   391-399      *
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome
    ## 
    ## [[2]]
    ## GRanges object with 2 ranges and 0 metadata columns:
    ##       seqnames    ranges strand
    ##          <Rle> <IRanges>  <Rle>
    ##   [1]     chrA   291-299      *
    ##   [2]     chrA   491-499      *
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

dbl$qbreaks
```

    ## GRangesList object of length 2:
    ## [[1]]
    ## GRanges object with 2 ranges and 0 metadata columns:
    ##       seqnames    ranges strand
    ##          <Rle> <IRanges>  <Rle>
    ##   [1]     chrB   191-199      *
    ##   [2]     chrB   391-399      *
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome
    ## 
    ## [[2]]
    ## GRanges object with 2 ranges and 0 metadata columns:
    ##       seqnames    ranges strand
    ##          <Rle> <IRanges>  <Rle>
    ##   [1]     chrB   291-299      *
    ##   [2]     chrB   491-499      *
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

The breakpoints of the two inversions alternate. On the *target* genome,
the first inversion is between the junctions `X|A` and `B|C`, and the
second one between `A|B` and `C|Y`; on the *query* genome, they are
between `X|b` and `c|A`, and between `b|c` and `A|Y`. On each genome,
the range of an inversion goes from its first to its last breakpoint
region. As the inversions overlap, the two ranges of one inversion do
not hold the same blocks: the first inversion spans `A B` on the
*target* genome and `b c` on the *query* genome.

Each junction of a pattern is a breakpoint of one of its inversions,
except when two inversions share a breakpoint. The two inversions of
`Twi a b` share their middle junction, which holds one breakpoint of
both, or two breakpoints close enough to fall in one region (see
*Breakpoint regions* below). In the 8 patterns of three inversions on 4
central blocks, five junctions serve six breakpoints: two of the
inversions then have three regions on one of the genomes, two of which
hold the breakpoint that they share, which can be in either.

The patterns `Twi`, `Dbl` and `Tpl` are thus a means of finding
inversions that are neighbours or overlap, and their names record where
each inversion was found. To measure how often inversions overlap or are
nested, count their breakpoints that fall in other inversions (see
*Iterating to find larger structural variants* below).

#### Transpositions

A transposition moves one block to another place, on the same sequence
or on another one. The word names this change of position, whatever its
mechanism: two insertions of one transposable element at different
places, one in each genome, can also be paired by a one-to-one alignment
and seen as a transposition. The moved block is therefore seen at two
places: on the *target* genome, between two blocks that are neighbours
on the *query* genome, and on the *query* genome, between two blocks
that are neighbours on the *target* genome. In `exampleTranslocation`,
the moved block is alone on its *query* sequence (`chrC`), so that only
its place on the *target* genome is seen:

``` r

exampleTranslocation
```

    ## GBreaks object with 3 ranges and 1 metadata column:
    ##       seqnames    ranges strand |        query
    ##          <Rle> <IRanges>  <Rle> |    <GRanges>
    ##   [1]     chrA   100-200      + | chrB:100-200
    ##   [2]     chrA   201-300      + | chrC:201-300
    ##   [3]     chrA   301-400      + | chrB:301-400
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

plotApairOfChrs(exampleTranslocation, main = "A transposition")
```

![](FindingStructuralVariants_files/figure-html/translocation-1.png)

``` r

findSVs(exampleTranslocation)[, c("type", "name")]
```

    ## GBreaks object with 1 range and 2 metadata columns:
    ##       seqnames    ranges strand |     type        name
    ##          <Rle> <IRanges>  <Rle> | <factor> <character>
    ##   [1]     chrA   201-300      + |      Tra       Tra A
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

Its name is `Tra A`, because it has the same orientation as its flanks;
when it was inverted, its name is `Tra a`:

``` r

findSVs(exampleTranslocation2)[, c("type", "name")]
```

    ## GBreaks object with 1 range and 2 metadata columns:
    ##       seqnames    ranges strand |     type        name
    ##          <Rle> <IRanges>  <Rle> | <factor> <character>
    ##   [1]     chrA   201-300      - |      Tra       Tra a
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

When both places are seen, the moved block is compared with two pairs of
flanks. In the object below, block 4 is between blocks 3 and 5 on the
*target* genome, and between blocks 2 and 1 on the *query* genome.
Blocks 3 and 5 are on the plus strand like block 4, but blocks 1 and 2
are on the minus strand: the moved block has the orientation of its
flanks at one place (`A`), and the opposite orientation at the other
(`a`). Such a transposition is named `Tra Aa`. Like any transposition,
it is on the strand of the moved block:

``` r

opposite <- permutationVectorToGBreaks(c(-3, -1, 4, 2, 5))
opposite
```

    ## GBreaks object with 5 ranges and 1 metadata column:
    ##       seqnames    ranges strand |         query
    ##          <Rle> <IRanges>  <Rle> |     <GRanges>
    ##   [1]    chrT1   100-189      - | chrQ1:300-389
    ##   [2]    chrT1   200-289      - | chrQ1:100-189
    ##   [3]    chrT1   300-389      + | chrQ1:400-489
    ##   [4]    chrT1   400-489      + | chrQ1:200-289
    ##   [5]    chrT1   500-589      + | chrQ1:500-589
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

plotApairOfChrs(opposite, main = "A transposition between places in opposite orientations")
```

![](FindingStructuralVariants_files/figure-html/translocationOpposite-1.png)

``` r

findSVs(opposite)[, c("type", "name")]
```

    ## GBreaks object with 1 range and 2 metadata columns:
    ##       seqnames    ranges strand |     type        name
    ##          <Rle> <IRanges>  <Rle> | <factor> <character>
    ##   [1]    chrT1   400-489      + |      Tra      Tra Aa
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

Here, another rearrangement inverted one of the two places. The same
name is given when the two places are on different sequences that are
aligned in opposite orientations. As the orientation of a contig or a
scaffold is arbitrary, the names of the transpositions between sequences
(`Tra A`, `Tra a` or `Tra Aa`) tell nothing on the orientation of the
move, unless the sequences were oriented.

A block moved over a single block exchanges their places: *target*
`X A B Y`, *query* `X B A Y`. Either block can be seen as the one that
moved. When they have the same size, the structural variant covers both,
and is named `Tra B A`:

``` r

exchange <- permutationVectorToGBreaks(c(1, 3, 2, 4))
exchange
```

    ## GBreaks object with 4 ranges and 1 metadata column:
    ##       seqnames    ranges strand |         query
    ##          <Rle> <IRanges>  <Rle> |     <GRanges>
    ##   [1]    chrT1   100-189      + | chrQ1:100-189
    ##   [2]    chrT1   200-289      + | chrQ1:300-389
    ##   [3]    chrT1   300-389      + | chrQ1:200-289
    ##   [4]    chrT1   400-489      + | chrQ1:400-489
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

findSVs(exchange)[, c("type", "name")]
```

    ## GBreaks object with 1 range and 2 metadata columns:
    ##       seqnames    ranges strand |     type        name
    ##          <Rle> <IRanges>  <Rle> | <factor> <character>
    ##   [1]    chrT1   200-389      + |      Tra     Tra B A
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

Otherwise, the smaller block is reported as the moved one; the size of a
block is the sum of its widths on the two genomes. This is the usual
case after coalescing, where the blocks over which a block moved have
become one block. Below, the second block is 30 bases wide and the third
one 90:

``` r

uneven <- exchange
uneven[2]       <- resize(uneven[2], 30)
uneven$query[2] <- resize(uneven$query[2], 30)
uneven
```

    ## GBreaks object with 4 ranges and 1 metadata column:
    ##       seqnames    ranges strand |         query
    ##          <Rle> <IRanges>  <Rle> |     <GRanges>
    ##   [1]    chrT1   100-189      + | chrQ1:100-189
    ##   [2]    chrT1   200-229      + | chrQ1:300-329
    ##   [3]    chrT1   300-389      + | chrQ1:200-289
    ##   [4]    chrT1   400-489      + | chrQ1:400-489
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

findSVs(uneven)[, c("type", "name")]
```

    ## GBreaks object with 1 range and 2 metadata columns:
    ##       seqnames    ranges strand |     type        name
    ##          <Rle> <IRanges>  <Rle> | <factor> <character>
    ##   [1]    chrT1   200-229      + |      Tra       Tra A
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

For the same reason, a moved block that is larger than the blocks
between its two places is not reported: moving these blocks the other
way explains the same difference, and which of them moved is in doubt.
The block remains in the object, and can become colinear with its flanks
once the blocks between its places are removed.

### Breakpoint regions

A breakpoint is a junction between two blocks that are neighbours on one
genome and not on the other, or whose relative orientation changed. The
DNA breakpoint is somewhere in the bases between the two blocks, which
are not aligned. The `tbreaks` and `qbreaks` columns hold these regions
on the *target* and the *query* genomes, as `GRangesList` objects: one
set of regions per structural variant, sorted along the genome.

``` r

sv <- findSVs(exampleInversion)
sv$tbreaks
```

    ## GRangesList object of length 1:
    ## [[1]]
    ## GRanges object with 2 ranges and 0 metadata columns:
    ##       seqnames    ranges strand
    ##          <Rle> <IRanges>  <Rle>
    ##   [1]     chrA   191-209      *
    ##   [2]     chrA   292-300      *
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

sv$qbreaks
```

    ## GRangesList object of length 1:
    ## [[1]]
    ## GRanges object with 2 ranges and 0 metadata columns:
    ##       seqnames    ranges strand
    ##          <Rle> <IRanges>  <Rle>
    ##   [1]     chrB   191-209      *
    ##   [2]     chrB   292-300      *
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

Here, 19 and 9 bases separate `A` from its flanks on both genomes. The
range of the regions goes from just after `X` to just before `Y`:

``` r

range(sv$tbreaks)
```

    ## GRangesList object of length 1:
    ## [[1]]
    ## GRanges object with 1 range and 0 metadata columns:
    ##       seqnames    ranges strand
    ##          <Rle> <IRanges>  <Rle>
    ##   [1]     chrA   191-300      *
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

When two blocks are adjacent, no base separates them, and the breakpoint
region has a width of zero: it is the junction between two bases. In
Bioconductor, a range of width zero is written with an end one less than
its start: `chrA:201-200` is the junction between the bases 200 and 201.
For example, the moved block of `exampleTranslocation` is adjacent to
its flanks on the *target* genome:

``` r

sv <- findSVs(exampleTranslocation)
sv$tbreaks
```

    ## GRangesList object of length 1:
    ## [[1]]
    ## GRanges object with 2 ranges and 0 metadata columns:
    ##       seqnames    ranges strand
    ##          <Rle> <IRanges>  <Rle>
    ##   [1]     chrA   201-200      *
    ##   [2]     chrA   301-300      *
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

width(sv$tbreaks)
```

    ## IntegerList of length 1
    ## [[1]] 0 0

The two inversions of twin inversions (`Twi a b`) share the region
between their blocks. Its width limits how far apart their breakpoints
can be: a region of a few bases is compatible with one breakpoint of
both inversions, and a wide one with two breakpoints that are close to
each other. The shared regions are those that two inversions of twins
both list:

``` r

twin <- findSVs(permutationVectorToGBreaks(c(1, -2, -3, 4)))
twin[, "name"]
```

    ## GBreaks object with 2 ranges and 1 metadata column:
    ##       seqnames    ranges strand |        name
    ##          <Rle> <IRanges>  <Rle> | <character>
    ##   [1]    chrT1   200-289      - |     Twi a b
    ##   [2]    chrT1   300-389      - |     Twi a b
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

regions <- unlist(twin[startsWith(twin$name, "Twi")]$tbreaks)
shared  <- regions[duplicated(regions)]
shared
```

    ## GRanges object with 1 range and 0 metadata columns:
    ##       seqnames    ranges strand
    ##          <Rle> <IRanges>  <Rle>
    ##   [1]    chrT1   290-299      *
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

width(shared)
```

    ## [1] 10

The same lines with `qbreaks` give the shared regions on the *query*
genome, and they work on the result of
[`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
too.

The regions of all structural variants can be gathered in one `GRanges`
object, for instance to compare them with a gene annotation:

``` r

unlist(findSVs(exchange)$tbreaks)
```

    ## GRanges object with 3 ranges and 0 metadata columns:
    ##       seqnames    ranges strand
    ##          <Rle> <IRanges>  <Rle>
    ##   [1]    chrT1   190-199      *
    ##   [2]    chrT1   290-299      *
    ##   [3]    chrT1   390-399      *
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

### Coalesce first

The genome pair below was made from ten colinear blocks. First, blocks 3
and 4 were inverted. Then, the segment from block 2 to block 6, which
contains them, was inverted. Last, block 8 was moved next to block 1.
[`permutationVectorToGBreaks()`](https://oist.github.io/GenomicBreaks/reference/permutationVectorToGBreaks.md)
makes a `GBreaks` object from the position of each block on the *query*
genome, negative on the minus strand.

``` r

query <- c(1, 8, -6, -5, 3, 4, -2, 7, 9, 10)     # The blocks in query order
v <- integer(10)
v[abs(query)] <- sign(query) * seq_along(query)  # The query position of each block
gb <- permutationVectorToGBreaks(v)
plotApairOfChrs(gb, main = "Ten blocks after three rearrangements")
```

![](FindingStructuralVariants_files/figure-html/tenBlocks-1.png)

``` r

findSVs(gb)[, c("type", "name")]
```

    ## GBreaks object with 1 range and 2 metadata columns:
    ##       seqnames    ranges strand |     type        name
    ##          <Rle> <IRanges>  <Rle> | <factor> <character>
    ##   [1]    chrT1   800-889      + |      Tra       Tra A
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

Only the transposition is found. Blocks 3 and 4 are colinear neighbours:
they are in the same order and orientation on both genomes. As two
blocks, they do not form the pattern of an inversion of one block with
blocks 2 and 5. Once they are merged with
[`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md),
the inversion is found:

``` r

findSVs(coalesce_contigs(gb))[, c("type", "name")]
```

    ## GBreaks object with 2 ranges and 2 metadata columns:
    ##       seqnames    ranges strand |     type        name
    ##          <Rle> <IRanges>  <Rle> | <factor> <character>
    ##   [1]    chrT1   300-489      + |      Inv       Inv a
    ##   [2]    chrT1   800-889      + |      Tra       Tra A
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

### Iterating to find larger structural variants

The second inversion is not found yet: blocks 2 to 6 become one block
only once the first inversion is removed, and blocks 7, 9 and 10 only
once the moved block 8 is removed.
[`removeSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
removes the rearranged blocks of the structural variants and coalesces
the blocks that become colinear, which reveals it:

``` r

coalesced <- coalesce_contigs(gb)
removed <- removeSVs(coalesced, findSVs(coalesced))
removed
```

    ## GBreaks object with 3 ranges and 2 metadata columns:
    ##       seqnames    ranges strand |          query     score
    ##          <Rle> <IRanges>  <Rle> |      <GRanges> <integer>
    ##   [1]    chrT1   100-189      + |  chrQ1:100-189        90
    ##   [2]    chrT1   200-689      - |  chrQ1:300-789       490
    ##   [3]    chrT1  700-1089      + | chrQ1:800-1089       390
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

plotApairOfChrs(removed, main = "After removing two structural variants")
```

![](FindingStructuralVariants_files/figure-html/remove-1.png)

``` r

findSVs(removed)[, c("type", "name")]
```

    ## GBreaks object with 1 range and 2 metadata columns:
    ##       seqnames    ranges strand |     type        name
    ##          <Rle> <IRanges>  <Rle> | <factor> <character>
    ##   [1]    chrT1   200-689      - |      Inv       Inv a
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

[`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
coalesces its input, then finds and removes structural variants until
none is found. It returns the structural variants of all iterations, and
keeps what remains in its metadata:

``` r

sv <- iterateSVs(gb)
sv
```

    ## GBreaks object with 3 ranges and 8 metadata columns:
    ##       seqnames    ranges strand |         query     score     type        name
    ##          <Rle> <IRanges>  <Rle> |     <GRanges> <integer> <factor> <character>
    ##   [1]    chrT1   300-489      + | chrQ1:500-689       190      Inv       Inv a
    ##   [2]    chrT1   800-889      + | chrQ1:200-289        90      Tra       Tra A
    ##   [3]    chrT1   200-689      - | chrQ1:300-789       490      Inv       Inv a
    ##                           tbreaks                     qbreaks iteration
    ##                     <GRangesList>               <GRangesList> <integer>
    ##   [1] chrT1:290-299,chrT1:490-499 chrQ1:490-499,chrQ1:690-699         1
    ##   [2] chrT1:790-799,chrT1:890-899               chrQ1:890-899         1
    ##   [3] chrT1:190-199,chrT1:690-699 chrQ1:190-299,chrQ1:790-799         2
    ##           scale
    ##       <numeric>
    ##   [1]         0
    ##   [2]         0
    ##   [3]         0
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

metadata(sv)$remaining
```

    ## GBreaks object with 1 range and 2 metadata columns:
    ##       seqnames    ranges strand |          query     score
    ##          <Rle> <IRanges>  <Rle> |      <GRanges> <integer>
    ##   [1]    chrT1  100-1089      + | chrQ1:100-1089       990
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

The three structural variants are found in two iterations, and one
colinear block remains: they explain all the differences between the two
genomes. The first inversion is on the plus strand because its flanks,
block 2 and the merged blocks 5 and 6, are on the minus strand, inside
the second inversion, which contains it: unlike the blocks of a
one-to-one alignment, structural variants can overlap.

The breakpoint regions of the second iteration are computed after the
removal of the structural variants of the first one, and can contain
their blocks. Here, the left breakpoint region of the second inversion
on the *query* genome spans block 8, which was moved between blocks 1
and 6, where that inversion has its breakpoint.

[`breakpointsInInversions()`](https://oist.github.io/GenomicBreaks/reference/breakpointsInInversions.md)
counts, for each structural variant, its breakpoint regions that fall in
another inversion. Here, both breakpoints of the first inversion fall in
the second one. Summed over the inversions, the count tells how often
inversions are nested or overlap, whatever the patterns in which they
were found:

``` r

breakpointsInInversions(sv)
```

    ## [1] 2 0 0

``` r

sum(breakpointsInInversions(sv)[sv$type == "Inv"])
```

    ## [1] 2

### Showing structural variants in an Oxford plot

The functions of this section,
[`highlightRegions()`](https://oist.github.io/GenomicBreaks/reference/highlightRegions.md),
[`addAdjacencies()`](https://oist.github.io/GenomicBreaks/reference/addAdjacencies.md),
[`svTypeOfAlignments()`](https://oist.github.io/GenomicBreaks/reference/svTypeOfAlignments.md)
and
[`makeParallelPlot()`](https://oist.github.io/GenomicBreaks/reference/makeParallelPlot.md),
are experimental: they may change in a minor release of the package.

[`highlightRegions()`](https://oist.github.io/GenomicBreaks/reference/highlightRegions.md)
marks structural variants on a plot made by
[`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md):
by default, it draws a rectangle around each of them, and a dot at each
breakpoint of each inversion, in the middle of its breakpoint regions.
With `shape = "none"`, it draws only the dots.

[`addAdjacencies()`](https://oist.github.io/GenomicBreaks/reference/addAdjacencies.md)
links each alignment to the next one on the *query* genome (or on the
*target* genome, with `genome = "target"`): an arrow goes from where an
alignment ends on that genome to where the next one starts. Between
colinear neighbours, an arrow is a short step along the diagonal; at a
breakpoint, it jumps to the next block. Following the arrows reads the
order of the blocks on that genome.

[`svTypeOfAlignments()`](https://oist.github.io/GenomicBreaks/reference/svTypeOfAlignments.md)
gives, for each alignment, the type of the narrowest structural variant
that contains it. Here, it is used to draw the moved block in grey:
[`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
can colour the alignments by any of their metadata columns.

``` r

coloured <- gb
coloured$colour <- ifelse(svTypeOfAlignments(gb, sv) %in% "Tra", "moved",
                          as.character(strand(gb)))
makeOxfordPlots(coloured, col = "colour") |>
  highlightRegions(sv, shape = "none") |>
  addAdjacencies(gb) +
  ggplot2::scale_colour_manual(name = "alignment",
                               values = c("+" = "#F8766D", "-" = "#00BFC4",
                                          moved = "grey50"))
```

![](FindingStructuralVariants_files/figure-html/oxfordArrows-1.png)

The arrows go from block 1 to the moved block 8, then to blocks 6 and 5,
3 and 4, 2, and 7: the order of the blocks on the *query* genome. The
dot of the left breakpoint of the second inversion is away from the
arrows: on the *query* genome, its breakpoint region spans the moved
block 8 (see above), and the dot is at the middle of that region, level
with the middle of block 8.

[`makeParallelPlot()`](https://oist.github.io/GenomicBreaks/reference/makeParallelPlot.md)
draws a pair of sequences as two bars, with a ribbon for each alignment.
Given the structural variants, it draws each inversion as an arc between
its breakpoints on each genome, above the *target* bar and below the
*query* bar, and joins its breakpoints on the two genomes. Nested
inversions give nested arcs, and overlapping inversions crossing arcs:

``` r

makeParallelPlot(gb, sv = sv)
```

![](FindingStructuralVariants_files/figure-html/parallelPlot-1.png)

### Iterating at several scales

In alignments of real genomes, short ranges that match no pattern, such
as alignments of repeats, stay between larger blocks. The blocks then
can not be coalesced, and the structural variants that they form with
their neighbours are not found. In the object below, an inversion is in
two blocks (2 and 5), with two short alignments to other sequences
between them:

``` r

hidden <- permutationVectorToGBreaks(c(1, -3, 5, 6, -2, 4), qsplit = c(4, 1, 1))
hidden[3:4]       <- resize(hidden[3:4], 20)
hidden$query[3:4] <- resize(hidden$query[3:4], 20)
hidden
```

    ## GBreaks object with 6 ranges and 1 metadata column:
    ##       seqnames    ranges strand |         query
    ##          <Rle> <IRanges>  <Rle> |     <GRanges>
    ##   [1]    chrT1   100-189      + | chrQ1:100-189
    ##   [2]    chrT1   200-289      - | chrQ1:300-389
    ##   [3]    chrT1   300-319      + | chrQ2:100-119
    ##   [4]    chrT1   400-419      + | chrQ3:100-119
    ##   [5]    chrT1   500-589      - | chrQ1:200-289
    ##   [6]    chrT1   600-689      + | chrQ1:400-489
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

iterateSVs(hidden, scales = 0)[, c("type", "name")]
```

    ## GBreaks object with 0 ranges and 2 metadata columns:
    ##    seqnames    ranges strand |     type        name
    ##       <Rle> <IRanges>  <Rle> | <factor> <character>
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

With several `scales`,
[`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
iterates at each scale in turn. Before the iterations of a scale, it
drops the ranges that remain and are narrower than the scale on either
genome, and coalesces the rest. The ranges are dropped only once the
patterns have failed to explain them, so that the structural variants
narrower than a scale are still found, at the lower scales:

``` r

sv2 <- iterateSVs(hidden, scales = c(0, 50))
sv2
```

    ## GBreaks object with 3 ranges and 8 metadata columns:
    ##       seqnames    ranges strand |         query     score     type        name
    ##          <Rle> <IRanges>  <Rle> |     <GRanges> <integer> <factor> <character>
    ##   [1]    chrT1   300-319      + | chrQ2:100-119        20      Unx         Unx
    ##   [2]    chrT1   400-419      + | chrQ3:100-119        20      Unx         Unx
    ##   [3]    chrT1   200-589      - | chrQ1:200-389       390      Inv       Inv a
    ##                           tbreaks                     qbreaks iteration
    ##                     <GRangesList>               <GRangesList> <integer>
    ##   [1] chrT1:290-299,chrT1:320-399                                     0
    ##   [2] chrT1:320-399,chrT1:420-499                                     0
    ##   [3] chrT1:190-199,chrT1:590-599 chrQ1:190-199,chrQ1:390-399         1
    ##           scale
    ##       <numeric>
    ##   [1]        50
    ##   [2]        50
    ##   [3]        50
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

The `scale` column gives the scale at which each structural variant was
found. Each dropped range is reported as an *unexplained* structural
variant (`Unx`): a range that the patterns did not explain, which can be
an alignment of repeats, or the only trace of a rearrangement that no
pattern describes. It has the ranges and the strand of the dropped
range, the scale at which it was dropped, and the `iteration` 0, as
ranges are dropped before the first iteration of a scale. Its breakpoint
regions are the bases between the dropped range and its neighbours on
each genome, at the time when it was dropped:

``` r

unexplained <- sv2[sv2$type == "Unx"]
unexplained$tbreaks
```

    ## GRangesList object of length 2:
    ## [[1]]
    ## GRanges object with 2 ranges and 0 metadata columns:
    ##       seqnames    ranges strand
    ##          <Rle> <IRanges>  <Rle>
    ##   [1]    chrT1   290-299      *
    ##   [2]    chrT1   320-399      *
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome
    ## 
    ## [[2]]
    ## GRanges object with 2 ranges and 0 metadata columns:
    ##       seqnames    ranges strand
    ##          <Rle> <IRanges>  <Rle>
    ##   [1]    chrT1   320-399      *
    ##   [2]    chrT1   420-499      *
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

unexplained$qbreaks
```

    ## GRangesList object of length 2:
    ## [[1]]
    ## GRanges object with 0 ranges and 0 metadata columns:
    ##    seqnames    ranges strand
    ##       <Rle> <IRanges>  <Rle>
    ##   -------
    ##   seqinfo: 3 sequences from an unspecified genome
    ## 
    ## [[2]]
    ## GRanges object with 0 ranges and 0 metadata columns:
    ##    seqnames    ranges strand
    ##       <Rle> <IRanges>  <Rle>
    ##   -------
    ##   seqinfo: 3 sequences from an unspecified genome

Here, the two dropped ranges are neighbours on the *target* genome and
share the region between them; on the *query* genome, each is alone on
its sequence and has no breakpoint region. Look at the remaining ranges
of the scale 0 before choosing the scales, and at the unexplained
structural variants afterwards. Scales that increase in steps drop the
shortest ranges first, and let the patterns explain the others before
their turn comes.

The scales are numbers of bases. By default,
[`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
iterates at the scales 0, 250, 500, 1000, 2000, 4000 and 8000
(experimental), which were chosen on alignments of real genomes. As the
blocks of the examples of this vignette are 90 bases wide, the default
would drop all of them that remain after the scale 0: the examples use
smaller scales, or `scales = 0`. A range that is alone on its sequence
on both genomes is never dropped, as it keeps no ranges apart.

### What remains

The object that remains after the last iteration is coalesced: none of
its ranges is colinear with the next one. Each junction between two of
its ranges is therefore a difference between the two genomes that no
structural variant explains, and
[`flagPairs()`](https://oist.github.io/GenomicBreaks/reference/flagPairs.md)
classifies these junctions. In the object below, blocks 3 and 5 are
inverted. Block 5 is the last one: an inversion at the end of a sequence
has only one flank, and matches no pattern.

``` r

ends <- permutationVectorToGBreaks(c(1, 2, -3, 4, -5))
sv3 <- iterateSVs(ends, scales = 0)
sv3[, c("type", "name")]
```

    ## GBreaks object with 1 range and 2 metadata columns:
    ##       seqnames    ranges strand |     type        name
    ##          <Rle> <IRanges>  <Rle> | <factor> <character>
    ##   [1]    chrT1   300-389      - |      Inv       Inv a
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

flagPairs(metadata(sv3)$remaining)
```

    ## GBreaks object with 2 ranges and 3 metadata columns:
    ##       seqnames    ranges strand |         query     score    pairs
    ##          <Rle> <IRanges>  <Rle> |     <GRanges> <integer> <factor>
    ##   [1]    chrT1   100-489      + | chrQ1:100-489       390      Inv
    ##   [2]    chrT1   500-589      - | chrQ1:500-589        90      Bnd
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

The inversion of block 3 is found. The pair that remains is of class
`Inv`: its two ranges are neighbours on both genomes, on opposite
strands, as at one breakpoint of an inversion. The other classes are
`Flp` (neighbours on both genomes, in opposite orders), `Scr` (ranges
that are not neighbours on the *query* genome), `Bnd` (the last range of
a sequence), and `Col` (colinear ranges), which a coalesced object does
not have.

### Patterns that are not in the list

[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
searches for the patterns of a list.
[`findWindows()`](https://oist.github.io/GenomicBreaks/reference/findWindows.md)
works from the bottom up: it reports every window of consecutive blocks
that starts and ends with colinear flanks, has no colinear neighbours
and holds no smaller window, whatever its pattern. Its `pattern` column
gives the pattern with its flanks, and its `name` column the name of the
pattern in the list, if any. The object below holds two inversions, two
exchanged neighbours, and three neighbouring inversions, which have no
pattern in the list:

``` r

several <- permutationVectorToGBreaks(c(1, -2, 3, 5, 4, 6, -7, 8, -9, -10, -11, 12))
windows <- findWindows(several)
windows
```

    ## GBreaks object with 4 ranges and 7 metadata columns:
    ##       seqnames    ranges strand |          query     score     pattern
    ##          <Rle> <IRanges>  <Rle> |      <GRanges> <integer> <character>
    ##   [1]    chrT1   200-289      + |  chrQ1:200-289        90       X a Y
    ##   [2]    chrT1   400-589      + |  chrQ1:400-589       190     X B A Y
    ##   [3]    chrT1   700-789      + |  chrQ1:700-789        90       X a Y
    ##   [4]    chrT1  900-1189      + | chrQ1:900-1189       290   X a b c Y
    ##              name                                         tbreaks
    ##       <character>                                   <GRangesList>
    ##   [1]       Inv a                     chrT1:190-199,chrT1:290-299
    ##   [2]        <NA>       chrT1:390-399,chrT1:490-499,chrT1:590-599
    ##   [3]       Inv a                     chrT1:690-699,chrT1:790-799
    ##   [4]        <NA> chrT1:890-899,chrT1:990-999,chrT1:1090-1099,...
    ##                                               qbreaks     index
    ##                                         <GRangesList> <IRanges>
    ##   [1]                     chrQ1:190-199,chrQ1:290-299         2
    ##   [2]       chrQ1:390-399,chrQ1:490-499,chrQ1:590-599       4-5
    ##   [3]                     chrQ1:690-699,chrQ1:790-799         7
    ##   [4] chrQ1:890-899,chrQ1:990-999,chrQ1:1090-1099,...      9-11
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

sort(table(windows$pattern), decreasing = TRUE)
```

    ## 
    ##     X a Y X a b c Y   X B A Y 
    ##         2         1         1

``` r

findSVs(several)[, c("type", "name")]
```

    ## GBreaks object with 3 ranges and 2 metadata columns:
    ##       seqnames    ranges strand |     type        name
    ##          <Rle> <IRanges>  <Rle> | <factor> <character>
    ##   [1]    chrT1   200-289      - |      Inv       Inv a
    ##   [2]    chrT1   400-589      + |      Tra     Tra B A
    ##   [3]    chrT1   700-789      - |      Inv       Inv a
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

A window without name is not always unexplained: `X B A Y` is the
pattern of two exchanged neighbours, which
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
reports as a transposition. The three neighbouring inversions,
`X a b c Y`, are not found by
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md).
The tables of the patterns of the coalesced object, and of the object
that remains after
[`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md),
tell which patterns an alignment has. A pattern seen once tells little;
the same pattern seen again and again, within one alignment or across
alignments, is a candidate for the list. The windows have an `index`
column, like the structural variants:
[`removeSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
removes their blocks, and
[`zoomOn()`](https://oist.github.io/GenomicBreaks/reference/zoomOn.md)
shows them.

### Looking at a structural variant

The structural variants of the later iterations are found in objects
from which blocks were removed.
[`zoomOn()`](https://oist.github.io/GenomicBreaks/reference/zoomOn.md)
extracts the region of a structural variant from any object, for
instance the original one, with some of its surroundings: `expand` is
the width added on each side, as a multiple of the width of the
structural variant. The blocks that cross the borders of the region are
cut there. Given several structural variants on one pair of sequences,
[`zoomOn()`](https://oist.github.io/GenomicBreaks/reference/zoomOn.md)
shows the region that spans them. The widest structural variant is the
one with the highest `score`:

``` r

widest <- sv[which.max(score(sv))]
widest
```

    ## GBreaks object with 1 range and 8 metadata columns:
    ##       seqnames    ranges strand |         query     score     type        name
    ##          <Rle> <IRanges>  <Rle> |     <GRanges> <integer> <factor> <character>
    ##   [1]    chrT1   200-689      - | chrQ1:300-789       490      Inv       Inv a
    ##                           tbreaks                     qbreaks iteration
    ##                     <GRangesList>               <GRangesList> <integer>
    ##   [1] chrT1:190-199,chrT1:690-699 chrQ1:190-299,chrQ1:790-799         2
    ##           scale
    ##       <numeric>
    ##   [1]         0
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

zoomOn(gb, widest, expand = 0.5)
```

    ## GBreaks object with 9 ranges and 1 metadata column:
    ##       seqnames    ranges strand |         query
    ##          <Rle> <IRanges>  <Rle> |     <GRanges>
    ##   [1]    chrT1   100-189      + | chrQ1:100-189
    ##   [2]    chrT1   200-289      - | chrQ1:700-789
    ##   [3]    chrT1   300-389      + | chrQ1:500-589
    ##   [4]    chrT1   400-489      + | chrQ1:600-689
    ##   [5]    chrT1   500-589      - | chrQ1:400-489
    ##   [6]    chrT1   600-689      - | chrQ1:300-389
    ##   [7]    chrT1   700-789      + | chrQ1:800-889
    ##   [8]    chrT1   800-889      + | chrQ1:200-289
    ##   [9]    chrT1   900-934      + | chrQ1:900-934
    ##   -------
    ##   seqinfo: 1 sequence from an unspecified genome

``` r

zoomOn(gb, widest, expand = 0.5) |>
  plotApairOfChrs(main = "The second inversion, in the original object")
```

![](FindingStructuralVariants_files/figure-html/zoom-1.png)

The region shows the second inversion between its flanks, blocks 1 and
7, with the first inversion inside it, and block 8, which was moved
between block 1 and the inversion on the *query* genome. With a smaller
`expand`, block 1 would be out of the region on the *query* genome,
where block 8 separates it from the inversion.

### Limitations

- Colinear neighbours hide patterns: coalesce the object before calling
  [`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md),
  or use
  [`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md).
- Ranges that match no pattern hide the structural variants of their
  neighbours until they are dropped (see *Iterating at several scales*).
- An inversion at the end of a sequence has only one flank: no pattern
  describes it, so it is not found. Its junction is among those that
  [`flagPairs()`](https://oist.github.io/GenomicBreaks/reference/flagPairs.md)
  classifies (see *What remains*).
- The structural variants are one explanation of the order and
  orientation of the blocks, found by matching local patterns; they are
  not guaranteed to be the most parsimonious one. Structural variants
  found in the same iteration can overlap;
  [`removeSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  removes all their blocks.
- A transposition tells that a block and its flanks are in different
  orders on the two genomes, not which of them moved. A moved block is
  compared with the blocks between its two places only when both places
  are seen on one sequence: the others are reported whatever their size.
  Read the wide transpositions with care.
- When the flanks of the two places where a moved block is seen are on
  opposite strands (`Tra Aa`), whether the moved block was inverted is
  unknown. For the transpositions between sequences of unknown
  orientation, it is unknown whatever the name.
- Blocks on the `*` strand (unknown orientation) never take part in
  inversions. Their treatment in transpositions is experimental.

### How it works

[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
matches patterns. It looks at all the windows of 3 to 7 consecutive
blocks on the *target* genome, names the pattern of each window as
above, and looks the names up in the table of
[`structuralVariantPatterns()`](https://oist.github.io/GenomicBreaks/reference/structuralVariantPatterns.md):
30 patterns, each in two readings, one for each strand of the flanks. It
finds transpositions with two other patterns, which are not windows of
consecutive blocks: the *payload region*, where the moved block is
between two blocks that are neighbours on the *query* genome, and the
*site*, where two neighbours on the *target* genome have the moved block
between them on the *query* genome (see the section *Transpositions* of
[`?findSVs`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)).
A rearrangement that leaves none of these patterns is not found.

R functions work on whole vectors at once: `x + 1` adds 1 to every
element of `x`.
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
takes advantage of this *vectorisation* to name the windows at all
positions together, instead of one after the other. The windows are held
in list classes of Bioconductor, such as `IntegerList`, which hold one
vector per window, and whose functions, such as
[`order()`](https://rdrr.io/r/base/order.html) or
[`unique()`](https://rdrr.io/r/base/unique.html), work on every window
at once. The results are Bioconductor objects too: the structural
variants form a `GBreaks` object, which is a `GRanges` object, and the
breakpoint regions are `GRangesList` objects. They can therefore be used
directly with the functions of the `GenomicRanges` package, such as
[`findOverlaps()`](https://rdrr.io/pkg/IRanges/man/findOverlaps-methods.html)
or `subsetByOverlaps()`, or exported to a file with the `rtracklayer`
package.

## Related work: an AI-driven bibliography

> **AI-driven bibliography, to be used as a seed for a proper literature
> search.** This section was compiled by AI agents (Claude Fable 5.2 for
> the search and the synthesis, Claude Opus 5.5 for its adaptation to
> this vignette; Anthropic), prompted by Charles Plessy, on 10 and 11
> December 2026, to place the approach of this vignette among published
> work. The search was not systematic: PubMed and PubMed Central,
> Crossref records, and a web search engine. Entries marked *not read in
> full* rest on an abstract or a database record only; the others rest
> on the full text, read from PubMed Central or through an automatic
> summary of the publisher’s page, so numbers must be checked against
> the papers before reuse. Each DOI was checked against its Crossref or
> PubMed record, except that of Bérard 2005, taken from its HAL record.
> Comparisons with GenomicBreaks are inferences of the agents, and the
> search can not show that something was never published.

Each element of the approach of this vignette has a precedent; their
combination was not found. The windows of
[`findWindows()`](https://oist.github.io/GenomicBreaks/reference/findWindows.md)
are components of signed permutations, known from the theory of sorting
by reversals, and iterating over them walks up the tree that the
components form. Typing rearrangements by local rules on such a tree is
what CREx does on mitochondrial gene orders. Hierarchies and size
thresholds on alignments of nucleotide sequences exist in nets,
GRIMM-Synteny, Mauve and Sibelia. Lists of what series of simple
structural variants produce exist for human genomes.

### Formal precursors

#### Windows as components

A window with colinear flanks is a known mathematical object. In a
signed permutation, a *component* is an interval from i to i + j, or
from −(i + j) to −i, that holds exactly the elements between its ends
and is not the union of two such intervals ([Bergeron
2004](https://doi.org/10.1007/978-3-540-27801-6_29), who trace the
object to work of Hannenhalli on translocations). Two components are
disjoint, nested with different ends, or overlap on one element, and
they form a tree. In a coalesced object, the windows that
[`findWindows()`](https://oist.github.io/GenomicBreaks/reference/findWindows.md)
reports are the components that contain no smaller component, and two
windows share a flank at most; the larger components appear once the
smaller ones are removed. Linear-time algorithms find, in one pass over
the permutation, the features on which the reversal distance depends,
components among them ([Bergeron
2002](https://doi.org/10.1093/bioinformatics/18.suppl_2.S54), not read
in full): an algorithm of this kind would not need the bound that
`maxCentral` sets to
[`findWindows()`](https://oist.github.io/GenomicBreaks/reference/findWindows.md),
at least when `tol` is infinite. The theory handles one permutation
without coordinates; GenomicBreaks adds several sequences per genome,
distances between blocks, widths, and blocks of unknown orientation.

#### Iteration as perfect scenarios

Removing the blocks of a structural variant, coalescing and searching
again, as
[`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
does, walks up a tree of common intervals. A scenario of reversals is
*perfect* when it never breaks a common interval. It can be read from
the *strong interval tree* of the permutation: when the tree has no
prime node, the reversals are the nodes whose sign differs from the sign
of their parent, found in linear time ([Bérard
2005](https://doi.org/10.1007/11557067_19), applied to 16 synteny blocks
of the X chromosomes of human, mouse and rat; journal version: [Bérard
2007](https://doi.org/10.1109/TCBB.2007.1011), not read in full; related
results: [Diekmann 2007](https://doi.org/10.1109/TCBB.2007.1042), not
read in full, and [Bernt 2006](https://doi.org/10.1109/TCBB.2006.38),
not read in full). Nested inversions are what such an iteration
recovers. Overlapping inversions break common intervals, so that a
perfect scenario needs more reversals than the inversions that happened:
in the pattern `X b c A Y` of two overlapping inversions (see
*Overlapping inversions* above), five nodes of the tree have a sign that
differs from the sign of their parent. This is an inference from the
definitions, not a statement of these papers; it is the case that the
patterns `Dbl` and `Tpl` cover.

#### Pattern rules on a tree

Typing events by local rules on such a tree was published for gene
orders. CREx ([Bernt
2007](https://doi.org/10.1093/bioinformatics/btm468)) reads a reversal
where a linear node has an orientation opposite to that of its parent, a
transposition where a linear node has exactly two children, both of
orientation opposite to its own, and a reverse transposition by a
similar rule; in prime nodes, it searches tandem duplications followed
by random losses, with a heuristic. It was validated on mitochondrial
genomes, and later applied to all known metazoan mitochondrial gene
orders ([Bernt 2011](https://doi.org/10.1186/1471-2105-12-S9-S6), not
read in full). EMRAE ([Zhao
2009](https://doi.org/10.1101/gr.086009.108)) applies rules to the
adjacencies of synteny blocks along a phylogeny: an inversion replaces
two adjacencies by two others, and a transposition changes three. It
reports partial scenarios, made of the events that have a clear
signature: 831 inversions, 237 transpositions, 15 translocations and 26
fusions or fissions among 3,356 blocks of 10 kb or more. Both work on
genes or on large blocks, without breakpoint regions at the scale of
nucleotides, and without patterns of composite inversions.

#### Chance expectations

A uniform random permutation is not a useful null model for counts of
windows. In a random permutation, the number of common intervals of two
elements tends to a Poisson law of mean 2, and larger ones vanish
([Bouvel 2011](https://doi.org/10.1142/S1793830911001280), who restate
earlier results of Uno and Yagiura and of Corteel and colleagues),
whereas an alignment can have hundreds of windows. Rearrangements
simulated at the rates observed in an alignment, for instance with
[`simulateRearrangements()`](https://oist.github.io/GenomicBreaks/reference/simulateRearrangements.md),
would give a more informative expectation.

### Methods on alignments

#### Hierarchies and scales

Nested structures and size thresholds are established on alignments of
nucleotide sequences, without types for composite patterns. In *nets*
([Kent 2003](https://doi.org/10.1073/pnas.1932072100)), chains of
alignments are placed by decreasing score, and lower-level chains fill
the gaps of higher ones, so that an inversion is an inverted chain in a
gap of its parent, at any depth. Between the human and mouse genomes,
that study counted about 2.0 inversions per megabase, with a median
width of 814 bases, and counted apart the inversions with a local
duplication (0.5 per megabase) or a partial one (0.7 per megabase), a
distinction that one-to-one alignments alone can not make. Nets are
asymmetric: each position of the reference genome is used once, the
other genome possibly several times. GRIMM-Synteny ([Pevzner
2003](https://doi.org/10.1101/gr.757503)) separates two scales with a
gap size and a minimum cluster size of 1 Mb each: 281 blocks and 245
rearrangements between them, and at least 3,170 microrearrangements
within blocks, counted apart. Mauve ([Darling
2004](https://doi.org/10.1101/gr.2289704)) removes the colinear blocks
of lowest weight one after the other and merges their neighbours, close
to what
[`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
does at each scale, but discards what it removes as spurious matches,
where
[`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
reports it as unexplained (`Unx`). Sibelia ([Minkin
2013](https://doi.org/10.1007/978-3-642-40453-5_17), not read in full)
and Ragout 2 ([Kolmogorov 2018](https://doi.org/10.1101/gr.236273.118),
not read in full) build synteny blocks at several scales, in a
hierarchy, by iterative simplification of a graph. How blocks are built
changes what is inferred: an amalgamation of blocks that ignores signs
merges any series of nested inversions into one block ([Peng
2006](https://doi.org/10.1371/journal.pcbi.0020014)), and estimates of
breakpoint reuse depend on how blocks are built and at which resolution
([Attie 2011](https://doi.org/10.1186/1471-2105-12-S9-S1); [Trinh
2004](https://doi.org/10.1093/bioinformatics/bth934), not read in full).

#### Assembly-based callers

Tools that compare genome assemblies type structural variants from
alignments, and stop at simple classes. SyRI ([Goel
2019](https://doi.org/10.1186/s13059-019-1911-0)) finds a path of
syntenic alignments, takes inverted alignments between two syntenic ones
as inversions, keeps the best set of inversions that neither overlap nor
conflict, and then calls translocations and duplications among the
remaining alignments. NucDiff ([Khelik
2017](https://doi.org/10.1186/s12859-017-1748-z)) has one class,
*reshuffling*, for neighbouring regions in a different order. SVIM-asm
([Heller 2021](https://doi.org/10.1093/bioinformatics/btaa1034)) has six
classes of structural variants. SVMU ([Chakraborty
2018](https://doi.org/10.1038/s41588-017-0010-y)) infers a duplication
in the query genome where two clusters of alignments overlap on the
reference genome. Assemblytics ([Nattestad
2016](https://doi.org/10.1093/bioinformatics/btw369), not read in full)
and MUM&Co ([O’Donnell
2020](https://doi.org/10.1093/bioinformatics/btaa115), not read in full)
are of the same kind. Breakpoint regions between synteny blocks, defined
on both genomes and narrowed by realignment, are the subject of
[Lemaitre 2008](https://doi.org/10.1186/1471-2105-9-286). None of the
classes listed in these articles covers neighbouring, overlapping or
triple inversions.

#### Composite structural variants

Lists of what series of simple structural variants produce exist for
human genomes, on other kinds of data. The PCAWG consortium ([Li
2020](https://doi.org/10.1038/s41586-019-1913-9)) built a library of all
the configurations that series of simple structural variants produce, to
a depth of five, and compared clusters of somatic structural variants
with it. NAHRwhals ([Höps
2024](https://doi.org/10.1038/s41467-024-52027-9)) replaces the list by
an exhaustive search, to a default depth of three, of the series of
rearrangements mediated by repeats that explain a segmented dot plot; it
found overlapping structural variants at 37 of 336 regions. [Collins
2017](https://doi.org/10.1186/s13059-017-1158-6) described 16 recurrent
subclasses of complex structural variants in the germline, 10 of them
unbalanced inversions, from long-insert sequencing of 689 participants.
In pangenome graphs, where callers of bubbles do not give the type of a
variant, INVPG_annot ([Romain
2026](https://doi.org/10.1093/nargab/lqag125)) annotates motifs of
inversions.

### Observations in genomes

#### Neighbouring and overlapping inversions

The composite patterns have counterparts in the cytogenetics of
*Drosophila*. Overlapping inversions ordered the gene arrangements of
*D. pseudoobscura* ([Sturtevant
1936](https://doi.org/10.1073/pnas.22.7.448), not read in full). In *D.
buzzatii*, two inversions in tandem that share their middle breakpoint,
as in the pattern `Twi a b`, were sequenced: neither of two alternatives
was found, inversions “separate but close”, which would leave a piece of
the original region between them, and overlapping inversions, and the
study distinguishes the clustering of breakpoints from their reuse
([Calvete 2012](https://doi.org/10.1093/molbev/mss067)). This is the
question of the width of the breakpoint region that the two inversions
of `Twi a b` share. In *D. subobscura*, of two breakpoints that several
inversions share at the cytological level, one is reused at the
molecular level and the other is not ([Orengo
2015](https://doi.org/10.1038/hdy.2015.4), not read in full). Inverted
duplications at the breakpoints of inversions, explained by staggered
breaks ([Ranz 2007](https://doi.org/10.1371/journal.pbio.0050152)), are
a reason to expect short duplicated sequences where one-to-one
alignments show a plain breakpoint.

#### Small inversions

Short inversions of one block were reported repeatedly, with artefacts
as the main concern. Among 298 pairs of genes adjacent in both *Candida
albicans* and *Saccharomyces cerevisiae*, 103 differ in order or
orientation, 91 by one inversion and 12 by two, and a cluster of three
genes is explained either by three inversions of one gene each or by two
short transpositions ([Seoighe
2000](https://doi.org/10.1073/pnas.240462997)): an ambiguity that a list
of patterns settles by a rule. From nets, 1,576 inversions were
predicted between the human and chimpanzee genomes, of which 23 were
confirmed experimentally ([Feuk
2005](https://doi.org/10.1371/journal.pgen.0010056)). A search for
*inplace inversions* with a likelihood ratio test found 6,007 between
the same genomes, of which 5,946 of 40 bases or less; 46.3 % of 4,351
short ones that are not in repeats lie next to a perfect inverted repeat
of 6 bases or more ([Hou
2011](https://doi.org/10.1093/bioinformatics/btr566)). Microinversions
were proposed as phylogenetic characters ([Chaisson
2006](https://doi.org/10.1073/pnas.0603984103), not read in full).

### What was not found

Four elements of the approach of this vignette were not found in the
search: a named list of patterns of composite inversions, matched on
one-to-one alignments of whole genomes; breakpoint regions on both
genomes attached to each structural variant, including each inversion of
a composite pattern; an iteration across scales that reports every block
that it removes, as part of a structural variant or as unexplained; and
a census of all the windows of an alignment, whatever their pattern. The
closest works are the components and their tree (Bergeron 2004), perfect
scenarios (Bérard 2005), CREx (Bernt 2007), nets (Kent 2003) and EMRAE
(Zhao 2009).
