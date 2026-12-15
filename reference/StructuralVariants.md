# Structural Variants

Concept examples of structural variants for test and demonstration
purpose

## Format

[`GBreaks`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
objects described in more details in the *Structural Variants* vignette,
available with the command
[`vignette("StructuralVariants", package = "GenomicBreaks")`](https://oist.github.io/GenomicBreaks/articles/StructuralVariants.md).

## Details

The variants represented here are the ones that can be represented in a
[`GBreaks`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
object. Short ones that are entirely contained in an aligned region, for
instance as a gap, are not covered

## See also

Other Structural variants:
[`breakpointsInInversions()`](https://oist.github.io/GenomicBreaks/reference/breakpointsInInversions.md),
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

Charles Plessy

## Examples

``` r
exampleColinear
#> GBreaks object with 2 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   100-150      + | chrB:100-150
#>   [2]     chrA   251-300      + | chrB:251-300
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleNotColinear
#> GBreaks object with 2 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   100-150      + | chrB:201-251
#>   [2]     chrA   251-300      + |  chrB:50-100
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleColinear3
#> GBreaks object with 3 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   100-200      + | chrB:100-200
#>   [2]     chrA   201-300      + | chrB:201-300
#>   [3]     chrA   301-400      + | chrB:301-400
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleColinear5
#> GBreaks object with 5 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   100-190      + | chrB:100-190
#>   [2]     chrA   200-290      + | chrB:200-290
#>   [3]     chrA   300-390      + | chrB:300-390
#>   [4]     chrA   400-490      + | chrB:400-490
#>   [5]     chrA   500-590      + | chrB:500-590
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleInversion
#> GBreaks object with 3 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   100-190      + | chrB:100-190
#>   [2]     chrA   210-291      - | chrB:210-291
#>   [3]     chrA   301-400      + | chrB:301-400
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleInversion5uncollapsed
#> GBreaks object with 5 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   100-190      + | chrB:100-190
#>   [2]     chrA   200-290      - | chrB:300-390
#>   [3]     chrA   300-390      - | chrB:200-290
#>   [4]     chrA   400-490      + | chrB:400-490
#>   [5]     chrA   500-590      + | chrB:500-590
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleNestedInversions
#> GBreaks object with 5 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   100-190      + | chrA:100-190
#>   [2]     chrA   200-290      - | chrA:400-490
#>   [3]     chrA   300-390      + | chrA:300-390
#>   [4]     chrA   400-490      - | chrA:200-290
#>   [5]     chrA   500-590      + | chrA:500-590
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleDoubleInversion1
#> GBreaks object with 5 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   100-190      + | chrB:100-190
#>   [2]     chrA   200-290      + | chrB:400-490
#>   [3]     chrA   300-390      - | chrB:200-290
#>   [4]     chrA   400-490      - | chrB:300-390
#>   [5]     chrA   500-590      + | chrB:500-590
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleClownInversion
#> GBreaks object with 7 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   100-190      - | chrB:500-590
#>   [2]     chrA   200-290      - | chrB:200-290
#>   [3]     chrA   300-340      + | chrB:400-440
#>   [4]     chrA   341-370      - | chrB:441-470
#>   [5]     chrA   371-390      + | chrB:471-490
#>   [6]     chrA   400-490      + | chrB:300-390
#>   [7]     chrA   500-590      - | chrB:100-190
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleTwinInversions
#> GBreaks object with 4 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   100-190      + | chrB:100-190
#>   [2]     chrA   200-290      - | chrB:200-290
#>   [3]     chrA   300-390      - | chrB:300-390
#>   [4]     chrA   400-490      + | chrB:400-490
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleInversionGarg2019
#> GBreaks object with 9 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   100-190      - | chrB:200-290
#>   [2]     chrA   200-290      + | chrB:500-590
#>   [3]     chrA   300-390      + | chrB:400-490
#>   [4]     chrA   400-490      - | chrB:100-190
#>   [5]     chrA   500-590      + | chrB:300-390
#>   [6]     chrA   600-690      + | chrB:600-690
#>   [7]     chrA   700-790      + | chrB:900-990
#>   [8]     chrA   800-890      - | chrB:700-790
#>   [9]     chrA   900-990      - | chrB:800-890
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleInversionBader2001
#> GBreaks object with 11 ranges and 1 metadata column:
#>        seqnames    ranges strand |          query
#>           <Rle> <IRanges>  <Rle> |      <GRanges>
#>    [1]     chrA   100-190      + |   chrB:300-390
#>    [2]     chrA   200-290      + |   chrB:900-990
#>    [3]     chrA   300-390      - |   chrB:700-790
#>    [4]     chrA   400-490      + |   chrB:500-590
#>    [5]     chrA   500-590      - | chrB:1000-1090
#>    [6]     chrA   600-690      + |   chrB:800-890
#>    [7]     chrA   700-790      + |   chrB:400-490
#>    [8]     chrA   800-890      - |   chrB:600-690
#>    [9]     chrA   900-990      + | chrB:1100-1190
#>   [10]     chrA 1000-1090      + |   chrB:200-290
#>   [11]     chrA 1100-1190      + |   chrB:100-190
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleInversionHP1999fig4a
#> GBreaks object with 8 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   100-190      + | chrB:500-590
#>   [2]     chrA   200-290      + | chrB:700-790
#>   [3]     chrA   300-390      + | chrB:600-690
#>   [4]     chrA   400-490      + | chrB:800-890
#>   [5]     chrA   500-590      + | chrB:100-190
#>   [6]     chrA   600-690      + | chrB:300-390
#>   [7]     chrA   700-790      + | chrB:200-290
#>   [8]     chrA   800-890      + | chrB:400-490
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleInversionHP1999fig4b
#> GBreaks object with 8 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   100-190      + | chrB:200-290
#>   [2]     chrA   200-290      + | chrB:400-490
#>   [3]     chrA   300-390      + | chrB:300-390
#>   [4]     chrA   400-490      + | chrB:500-590
#>   [5]     chrA   500-590      + | chrB:700-790
#>   [6]     chrA   600-690      + | chrB:600-690
#>   [7]     chrA   700-790      + | chrB:800-890
#>   [8]     chrA   800-890      + | chrB:100-190
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleInversionBergeron2005a
#> GBreaks object with 11 ranges and 1 metadata column:
#>        seqnames    ranges strand |          query
#>           <Rle> <IRanges>  <Rle> |      <GRanges>
#>    [1]     chrA   100-190      + |   chrB:100-190
#>    [2]     chrA   200-290      + |   chrB:300-390
#>    [3]     chrA   300-390      + |   chrB:200-290
#>    [4]     chrA   400-490      + |   chrB:400-490
#>    [5]     chrA   500-590      + |   chrB:600-690
#>    [6]     chrA   600-690      + |   chrB:800-890
#>    [7]     chrA   700-790      + |   chrB:700-790
#>    [8]     chrA   800-890      + |   chrB:900-990
#>    [9]     chrA   900-990      + | chrB:1000-1090
#>   [10]     chrA 1000-1090      + |   chrB:500-590
#>   [11]     chrA 1100-1190      + | chrB:1100-1190
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleInversionBergeron2005b
#> GBreaks object with 17 ranges and 1 metadata column:
#>        seqnames    ranges strand |          query
#>           <Rle> <IRanges>  <Rle> |      <GRanges>
#>    [1]     chrA   100-190      + |   chrB:100-190
#>    [2]     chrA   200-290      - |   chrB:400-490
#>    [3]     chrA   300-390      + |   chrB:200-290
#>    [4]     chrA   400-490      + |   chrB:300-390
#>    [5]     chrA   500-590      + |   chrB:500-590
#>    ...      ...       ...    ... .            ...
#>   [13]     chrA 1300-1390      - | chrB:1100-1190
#>   [14]     chrA 1400-1490      - | chrB:1200-1290
#>   [15]     chrA 1500-1590      - | chrB:1000-1090
#>   [16]     chrA 1600-1690      + |   chrB:900-990
#>   [17]     chrA 1700-1790      + | chrB:1700-1790
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleTranslocation
#> GBreaks object with 3 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   100-200      + | chrB:100-200
#>   [2]     chrA   201-300      + | chrC:201-300
#>   [3]     chrA   301-400      + | chrB:301-400
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleTranslocation2
#> GBreaks object with 3 ranges and 1 metadata column:
#>       seqnames    ranges strand |        query
#>          <Rle> <IRanges>  <Rle> |    <GRanges>
#>   [1]     chrA   100-200      + | chrB:100-200
#>   [2]     chrA   201-300      - | chrC:201-300
#>   [3]     chrA   301-400      + | chrB:301-400
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleGenomicBreaks
#> GBreaks object with 1232 ranges and 1 metadata column:
#>          seqnames    ranges strand |          query
#>             <Rle> <IRanges>  <Rle> |      <GRanges>
#>      [1]     chrA      1-50      - | chrB:9495-9536
#>      [2]     chrA     51-55      + | chrB:9461-9465
#>      [3]     chrA     56-65      - |   chrB:405-406
#>      [4]     chrA     66-70      + |   chrB:416-420
#>      [5]     chrA     71-75      + |   chrB:426-430
#>      ...      ...       ...    ... .            ...
#>   [1228]     chrA 9466-9475      + | chrB:9116-9125
#>   [1229]     chrA 9476-9480      + | chrB:9131-9135
#>   [1230]     chrA 9481-9485      + |   chrB:246-250
#>   [1231]     chrA 9486-9490      + | chrB:9126-9130
#>   [1232]     chrA 9491-9540      - |      chrB:5-46
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
exampleJustAClown
#> GBreaks object with 685 ranges and 1 metadata column:
#>         seqnames    ranges strand |          query
#>            <Rle> <IRanges>  <Rle> |      <GRanges>
#>     [1]     chrA       1-5      + |   chrB:596-600
#>     [2]     chrA      6-10      + | chrB:3486-3490
#>     [3]     chrA     11-15      + | chrB:1251-1255
#>     [4]     chrA     16-20      + | chrB:2006-2010
#>     [5]     chrA     21-25      + | chrB:3471-3475
#>     ...      ...       ...    ... .            ...
#>   [681]     chrA 3736-3740      + | chrB:3506-3510
#>   [682]     chrA 3741-3745      + | chrB:3516-3520
#>   [683]     chrA 3746-3750      + | chrB:3371-3375
#>   [684]     chrA 3751-3755      + | chrB:3016-3020
#>   [685]     chrA 3756-3760      + | chrB:3346-3350
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome
```
