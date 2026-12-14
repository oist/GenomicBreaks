# Introduction to GenomicBreaks

``` r

knitr::opts_chunk$set(cache = TRUE)
knitr::opts_knit$set(verbose = TRUE)
```

## Introduction

The *GenomicBreaks* R package contains tools for visualising and
analysing characteristics associated with *breakpoints* between pairs of
*genomes*.

### Load pacakges

By loading *GenomicBreaks*, the *GenomicRanges* package is automatically
loaded too. But we have to load *ggplot2* if we want to customise the
output of the plotting functions of *GenomicBreaks*.

``` r

library('GenomicBreaks') |> suppressPackageStartupMessages()
library('ggplot2')
```

We will use yeast data as an example. The genome of *Saccharomyces
cerevisiae* is available in Bioconductor so let’s load its BSgenome
package. After loading a `Scerevisiae` object is invisibly exported.

``` r

library("BSgenome.Scerevisiae.UCSC.sacCer3") |> suppressPackageStartupMessages()
```

### Example data

This package contains example data files representing the alignment of
two closely related *Saccharomyces* yeast genomes, and of two more
distantly related homologous chromosomes of *Sordariomycetes*
filamentous fungi.

#### *Saccharomyces cerevisiae* – *S. paradoxus*

Alignment of the *Saccharomyces paradoxus* genome version `ASM207905v1`
to the `SacCer3` reference genome of *S. cerevisiae*, produced with the
Nextflow [pairwise alignment
pipeline](https://github.com/oist/plessy_pairwiseGenomeComparison) and
converted to
[GFF3](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md)
format with the `maf-convert gff -J 1000000` command of the
[LAST](https://gitlab.com/mcfrith/last/-/blob/main/doc/maf-convert.rst)
package.

Note that the since *GenomicBreaks* can also load alignments in MAF
format directly, (see
[`load_genomic_breaks()`](https://oist.github.io/GenomicBreaks/reference/load_genomic_breaks.md))
you usually do not need to convert the pipeline output to GFF3 format.

``` r

exdata_Sac <- system.file("extdata/SacCer3__SacPar.gff3.gz", package = "GenomicBreaks")
```

#### *Neurospora crassa* chromosome III – *Podospora comata* chromosome 7

Alignment of the *Neurospora crassa* genome version `NC12` downloaded
from ENSEMBL 52, to the *Podospora comata* genome version `ASM1735489v1`
downloaded from `GenBank`, produce with the same commands as above. The
alignment was then filtered to reduce the size and complexity of the
example data, by retaining only the matches between chromosome III and
chromosome 7 (`CP071499`).

``` r

exdata_Neu <- system.file("extdata/NeuCra__PodCom.III__7.gff3.gz", package = "GenomicBreaks")
```

## GBreaks objects

Pairwise genome alignments are loaded in
[`GBreaks()`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
objects that wrap the `GRanges` class. By convention, we write that the
*query* genome (the one that was provided as a FASTA file) is aligned to
the *target* genome (the one that was indexed by the aligner). The
*target* genome (on the left) is the main part of the object, and the
*query* genome information (right) is contained in the metadata columns
(`mcols`) of the structure. Information on contig or scaffold length is
optionaly loaded from `BSgenome` objects, from which `seqinfo` data is
extracted and passed to the `GRanges`. By convention, strand information
of the alignment is held by the *target* `GRanges`, and the *query*
`GRanges` are strandless. The objects are sorted by `seqname` first.

``` r

gb <- load_genomic_breaks(exdata_Sac, Scerevisiae)
gb
```

    ## GBreaks object with 505 ranges and 2 metadata columns:
    ##         seqnames      ranges strand |     score                   query
    ##            <Rle>   <IRanges>  <Rle> | <numeric>               <GRanges>
    ##     [1]     chrI  5860-10010      + |     10609  NC_047487.1:8723-12716
    ##     [2]     chrI 11157-11782      + |      1253 NC_047487.1:13035-13680
    ##     [3]     chrI 25371-26528      + |      3651 NC_047487.1:15380-16537
    ##     [4]     chrI 26849-29699      + |      6130 NC_047487.1:17263-20175
    ##     [5]     chrI 29937-30607      + |       767 NC_047487.1:20203-20866
    ##     ...      ...         ...    ... .       ...                     ...
    ##   [501]     chrM 67039-67870      + |      1441   NC_018044.1:7758-8439
    ##   [502]     chrM 68205-68580      + |       830   NC_018044.1:8783-9180
    ##   [503]     chrM 69178-76168      + |     14528  NC_018044.1:9650-16261
    ##   [504]     chrM 77356-80022      + |      8066 NC_018044.1:53206-55865
    ##   [505]     chrM 80919-85779      + |      6712 NC_018044.1:57885-61592
    ##   -------
    ##   seqinfo: 17 sequences (1 circular) from sacCer3 genome

``` r

gb$query
```

    ## GRanges object with 505 ranges and 0 metadata columns:
    ##            seqnames      ranges strand
    ##               <Rle>   <IRanges>  <Rle>
    ##     [1] NC_047487.1  8723-12716      *
    ##     [2] NC_047487.1 13035-13680      *
    ##     [3] NC_047487.1 15380-16537      *
    ##     [4] NC_047487.1 17263-20175      *
    ##     [5] NC_047487.1 20203-20866      *
    ##     ...         ...         ...    ...
    ##   [501] NC_018044.1   7758-8439      *
    ##   [502] NC_018044.1   8783-9180      *
    ##   [503] NC_018044.1  9650-16261      *
    ##   [504] NC_018044.1 53206-55865      *
    ##   [505] NC_018044.1 57885-61592      *
    ##   -------
    ##   seqinfo: 17 sequences from an unspecified genome; no seqlengths

``` r

# No BSgenome available for N. crassa and P. comata.
# This data does not contain match_part entries, so set the type parameter.
gb_Neu <- load_genomic_breaks(exdata_Neu, type = "match")
```

### Maniuplation of GBreaks objects with plyranges

With the *plyranges* Bioconductor package it is easy to manipulate
`GBreaks` objects, in particular when filtering on features of the
*query* genome. This package is not automatically installed; so you may
need to do it yourself.

``` r

# BiocManager::install('plyranges')
library("plyranges") |> suppressPackageStartupMessages()

# Subset for chrI on the target genome.
gb |> filter(seqnames == "chrI")
```

    ## GBreaks object with 22 ranges and 2 metadata columns:
    ##        seqnames        ranges strand |     score                     query
    ##           <Rle>     <IRanges>  <Rle> | <numeric>                 <GRanges>
    ##    [1]     chrI    5860-10010      + |     10609    NC_047487.1:8723-12716
    ##    [2]     chrI   11157-11782      + |      1253   NC_047487.1:13035-13680
    ##    [3]     chrI   25371-26528      + |      3651   NC_047487.1:15380-16537
    ##    [4]     chrI   26849-29699      + |      6130   NC_047487.1:17263-20175
    ##    [5]     chrI   29937-30607      + |       767   NC_047487.1:20203-20866
    ##    ...      ...           ...    ... .       ...                       ...
    ##   [18]     chrI 197472-198417      + |       644 NC_047487.1:187015-188000
    ##   [19]     chrI 198484-200975      + |      9880 NC_047487.1:192875-195376
    ##   [20]     chrI 200976-204211      + |     11801 NC_047487.1:195559-198812
    ##   [21]     chrI 205647-208058      + |      8709 NC_047494.1:515228-517518
    ##   [22]     chrI 224773-227362      + |     11047 NC_047487.1:224711-227317
    ##   -------
    ##   seqinfo: 17 sequences (1 circular) from sacCer3 genome

``` r

# Subset for NC_047487.1 on the query genome
gb |> filter(seqnames(query) == "NC_047487.1")
```

    ## GBreaks object with 24 ranges and 2 metadata columns:
    ##        seqnames        ranges strand |     score                     query
    ##           <Rle>     <IRanges>  <Rle> | <numeric>                 <GRanges>
    ##    [1]     chrI    5860-10010      + |     10609    NC_047487.1:8723-12716
    ##    [2]     chrI   11157-11782      + |      1253   NC_047487.1:13035-13680
    ##    [3]     chrI   25371-26528      + |      3651   NC_047487.1:15380-16537
    ##    [4]     chrI   26849-29699      + |      6130   NC_047487.1:17263-20175
    ##    [5]     chrI   29937-30607      + |       767   NC_047487.1:20203-20866
    ##    ...      ...           ...    ... .       ...                       ...
    ##   [20]     chrI 200976-204211      + |     11801 NC_047487.1:195559-198812
    ##   [21]     chrI 224773-227362      + |     11047 NC_047487.1:224711-227317
    ##   [22]   chrVII 402974-403256      + |       730 NC_047487.1:179771-180020
    ##   [23]  chrVIII 527711-528802      + |      3617 NC_047487.1:202798-203906
    ##   [24]  chrVIII 530396-533532      + |      6424 NC_047487.1:205275-208524
    ##   -------
    ##   seqinfo: 17 sequences (1 circular) from sacCer3 genome

``` r

# Add or modify columns on the fly
gb |> mutate("Width" = width) |> head(3)
```

    ## GBreaks object with 3 ranges and 3 metadata columns:
    ##       seqnames      ranges strand |     score                   query     Width
    ##          <Rle>   <IRanges>  <Rle> | <numeric>               <GRanges> <integer>
    ##   [1]     chrI  5860-10010      + |     10609  NC_047487.1:8723-12716      4151
    ##   [2]     chrI 11157-11782      + |      1253 NC_047487.1:13035-13680       626
    ##   [3]     chrI 25371-26528      + |      3651 NC_047487.1:15380-16537      1158
    ##   -------
    ##   seqinfo: 17 sequences (1 circular) from sacCer3 genome

``` r

gb |> mutate("score" = width) |> head(3)
```

    ## GBreaks object with 3 ranges and 2 metadata columns:
    ##       seqnames      ranges strand |     score                   query
    ##          <Rle>   <IRanges>  <Rle> | <integer>               <GRanges>
    ##   [1]     chrI  5860-10010      + |      4151  NC_047487.1:8723-12716
    ##   [2]     chrI 11157-11782      + |       626 NC_047487.1:13035-13680
    ##   [3]     chrI 25371-26528      + |      1158 NC_047487.1:15380-16537
    ##   -------
    ##   seqinfo: 17 sequences (1 circular) from sacCer3 genome

``` r

# Etc…
```

See the [vignette of
*plyranges*](https://bioconductor.org/packages/release/bioc/vignettes/plyranges/inst/doc/an-introduction.html)
for more details.

### Subsetting with core Bioconductor functions

Some core Bioconductor functions from the `GenomicRanges` package have
been adapted to work on `GBreaks` objects.

The `?%in%` operator returns a `TRUE` or `FALSE` value per element in
its first argument if they match in the second argument. Here is a toy
example:

``` r

gb[4:5] %in% gb
```

    ## [1] TRUE TRUE

For
[`?subsetByOverlaps`](https://rdrr.io/pkg/IRanges/man/findOverlaps-methods.html),
one match on either the *target* or the *query* genome is enough.

``` r

gb |> subsetByOverlaps(GRanges("chrI:200000-240000"))
```

    ## GBreaks object with 4 ranges and 2 metadata columns:
    ##       seqnames        ranges strand |     score                     query
    ##          <Rle>     <IRanges>  <Rle> | <numeric>                 <GRanges>
    ##   [1]     chrI 198484-200975      + |      9880 NC_047487.1:192875-195376
    ##   [2]     chrI 200976-204211      + |     11801 NC_047487.1:195559-198812
    ##   [3]     chrI 205647-208058      + |      8709 NC_047494.1:515228-517518
    ##   [4]     chrI 224773-227362      + |     11047 NC_047487.1:224711-227317
    ##   -------
    ##   seqinfo: 17 sequences (1 circular) from sacCer3 genome

``` r

gb |> subsetByOverlaps(GBreaks( target = GRanges("chrI:200000-240000")
                              ,  query = GRanges("NC_047494.1:200000-800000")))
```

    ## GBreaks object with 14 ranges and 2 metadata columns:
    ##        seqnames        ranges strand |     score                     query
    ##           <Rle>     <IRanges>  <Rle> | <numeric>                 <GRanges>
    ##    [1]     chrI 198484-200975      + |      9880 NC_047487.1:192875-195376
    ##    [2]     chrI 200976-204211      + |     11801 NC_047487.1:195559-198812
    ##    [3]     chrI 205647-208058      + |      8709 NC_047494.1:515228-517518
    ##    [4]     chrI 224773-227362      + |     11047 NC_047487.1:224711-227317
    ##    [5]  chrVIII 214336-237947      + |     98269 NC_047494.1:199224-222890
    ##    ...      ...           ...    ... .       ...                       ...
    ##   [10]  chrVIII 392227-463918      + |    286060 NC_047494.1:377750-449530
    ##   [11]  chrVIII 463919-466794      + |     11508 NC_047494.1:449874-452585
    ##   [12]  chrVIII 466808-520394      + |    223091 NC_047494.1:452922-506473
    ##   [13]  chrVIII 520644-523428      + |      5768 NC_047494.1:506784-509589
    ##   [14]  chrVIII 523430-526473      + |      5029 NC_047494.1:509966-512985
    ##   -------
    ##   seqinfo: 17 sequences (1 circular) from sacCer3 genome

### Arms

If the positions of the centromeres are known, an annotation file can be
crafted to indicate the coordinates of the short and long arms, and
[`findOverlaps()`](https://rdrr.io/pkg/IRanges/man/findOverlaps-methods.html)
can transfer this annotation to the `GBreaks` object. With
`select = "first"`, an alignment that overlaps both arms takes the first
one.

``` r

annot <- GRanges(c("chrI:1-151465", "chrI:151582-230218"))
annot$Type <- c("short", "long")
arms <- gb
arms$Arm <- annot$Type[findOverlaps(arms, annot, select = "first")]
arms
```

    ## GBreaks object with 505 ranges and 3 metadata columns:
    ##         seqnames      ranges strand |     score                   query
    ##            <Rle>   <IRanges>  <Rle> | <numeric>               <GRanges>
    ##     [1]     chrI  5860-10010      + |     10609  NC_047487.1:8723-12716
    ##     [2]     chrI 11157-11782      + |      1253 NC_047487.1:13035-13680
    ##     [3]     chrI 25371-26528      + |      3651 NC_047487.1:15380-16537
    ##     [4]     chrI 26849-29699      + |      6130 NC_047487.1:17263-20175
    ##     [5]     chrI 29937-30607      + |       767 NC_047487.1:20203-20866
    ##     ...      ...         ...    ... .       ...                     ...
    ##   [501]     chrM 67039-67870      + |      1441   NC_018044.1:7758-8439
    ##   [502]     chrM 68205-68580      + |       830   NC_018044.1:8783-9180
    ##   [503]     chrM 69178-76168      + |     14528  NC_018044.1:9650-16261
    ##   [504]     chrM 77356-80022      + |      8066 NC_018044.1:53206-55865
    ##   [505]     chrM 80919-85779      + |      6712 NC_018044.1:57885-61592
    ##                 Arm
    ##         <character>
    ##     [1]       short
    ##     [2]       short
    ##     [3]       short
    ##     [4]       short
    ##     [5]       short
    ##     ...         ...
    ##   [501]        <NA>
    ##   [502]        <NA>
    ##   [503]        <NA>
    ##   [504]        <NA>
    ##   [505]        <NA>
    ##   -------
    ##   seqinfo: 17 sequences (1 circular) from sacCer3 genome

### Measures of distance

#### Synteny index

Ad-hoc index measuring to what extent a scaffold of the *target* genome
is mostly aligned to a single scaffold in the *query* genome. See
[`?synteny_index`](https://oist.github.io/GenomicBreaks/reference/synteny_index.md)
for details. One limitation to the use of this index is that it requires
that at least the *query* genome is a complete chromosome assembly.

``` r

synteny_index(gb)
```

    ## [1] 0.9954872

``` r

synteny_index(swap(gb))
```

    ## [1] 0.9954982

#### Correlation

Ad-hoc index measuring the correlation of the coordinates of the
syntenic alignments in scaffolds of a *target* genome and their best
match in the *query* genome. See
[`?correlation_index`](https://oist.github.io/GenomicBreaks/reference/correlation_index.md)
for details. This index is more robust to the presence of uncollapsed
haplotypes in the *query* genome.

``` r

correlation_index(gb)
```

    ## [1] 0.9942222

``` r

correlation_index(swap(gb))
```

    ## [1] 0.9946129

``` r

correlation_index(gb_Neu)
```

    ## [1] -0.7223019

#### Gene Order Conservation

The [`GOC()`](https://oist.github.io/GenomicBreaks/reference/GOC.md)
function calcluates the Gene Order Conservation number defined by Rocha
(2003, <https://doi.org/10.1016/j.tig.2003.09.011>) as “*the average
number of orthologues for which the consecutive orthologue co-occurs
close by in the other genome. It varies between 0 (no co-occurrence) and
1 (complete gene order conservation)*”.

*Note that calculating GOC on whole-genome alignments is not expected to
produce meaningful results, and the example below is just to show that
the computation is possible. This function is more useful when comparing
the position of orthologues, represented in a `GBreaks` object.*

``` r

GOC(gb)
```

    ## [1] 0.9227557

``` r

GOC(swap(gb))
```

    ## [1] 0.9123173

``` r

GOC(gb_Neu)
```

    ## [1] 0.5137363

#### Strand randomisation index

The
[`?strand_randomisation_index`](https://oist.github.io/GenomicBreaks/reference/strand_randomisation_index.md)
tends towards zero when within each feature of the *target* genome there
are as many bases aligned to the plus and on the minus strands. It tends
towards 1 when within each feature most bases are aligned to the same
strand.

``` r

strand_randomisation_index(gb)
```

    ## [1] 0.989879

``` r

strand_randomisation_index(gb_Neu)
```

    ## [1] 0.01298783

### Coalescing alignments

Large syntenic regions can often appear cluttered with alignment breaks,
spanning just a few basepairs. They are either an artefact (for instance
in case of incomplete purge of haplotypes) and or true breakpoint. The
algorithm in
[`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md)
is used to produce a new GRanges object with fewer alignment breaks by
coalescing alignments separated by short (user specified) distances.
This distance need be agreeable in both the target and query genome in
order for the coalescion to happen.

For example, coalescing gaps of less than 500 basepairs in the `gb`
alignment:

``` r

coa <- coalesce_contigs(gb)
length(gb)
```

    ## [1] 505

``` r

length(coa)
```

    ## [1] 88

The resulting `GBreaks` object has far fewer alignments and therefore
far fewer alignment stops. The algorithm is an initial step in alignment
stop filtering, with the goal of a reduced number of alignment stops
that have a high probability of being breakpoints.

### Genome plots with genoPlotR

#### Plotting alignments versus plotting coalesced regions

To visualise synteny it is clearer to plot from the coalseced objects.

``` r

plotApairOfChrs(gb,  "chrI", main = "S. cerevisiae / S. paradoxus")
```

![](GenomicBreaks_files/figure-html/plotApairOfChrs_Sac-1.png)

``` r

plotApairOfChrs(coa, "chrI", main = "S. cerevisiae / S. paradoxus")
```

![](GenomicBreaks_files/figure-html/plotApairOfChrs_Sac-2.png)

#### Flipping a chromosome

In the genome sequences of *N. crassa* and *P. comata*, the homologous
chromosomes `III` and `7` have been assembled on reverse orientations.
It is possible to *“reverse-complement”* a sequence feature with the
[`?reverse`](https://oist.github.io/GenomicBreaks/reference/reverse.md)
function of *GenomicBreaks*. To reverse-complement a sequence, one needs
to know its length. When this information is not available in the
`seqlengths` slot of the object, the *GenomicBreaks* function
[`?forceSeqLengths`](https://oist.github.io/GenomicBreaks/reference/forceSeqLengths.md)
can be used to estimate it based on the coordinate of the most distal
alignment.

``` r

plotApairOfChrs(gb_Neu, main = "Neurospora crassa chrIII / Podospora comata chr7")
```

![](GenomicBreaks_files/figure-html/plotApairOfChrs_Neu-1.png)

``` r

gb_Neu |> forceSeqLengths() |> reverse(query = TRUE) |>
  plotApairOfChrs(main = "Neurospora crassa chrIII / Podospora comata chr7 (rev-complemented)")
```

![](GenomicBreaks_files/figure-html/plotApairOfChrs_Neu-2.png)

### “Oxford” dot plots

The function
[`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
outputs “Oxford” macrosynteny plots in which all the sequence levels are
merged, and the alignments are coloured by strand. By default
(`diag = TRUE`), the *query* sequences are reordered and, when there are
several, the ones aligned in the opposite orientation are
reverse-complemented and marked with `(-)`, so that the alignments
follow the diagonal (see
[`?orientQuerySeqLevels`](https://oist.github.io/GenomicBreaks/reference/orientQuerySeqLevels.md)).
To plot a part of an object, such as a structural variant and its
surroundings, with the same orientations as in the plot of the whole
object, pass the whole object as `diag`, for instance
`makeOxfordPlots(zoomOn(gb, region), diag = gb)`.

``` r

makeOxfordPlots(gb)
```

![](GenomicBreaks_files/figure-html/oxford_plots-1.png)

``` r

makeOxfordPlots(gb_Neu, col = "strand") +
  ggtitle("N. crassa chrIII vs P. comata chr7 “Oxford” plot")
```

![](GenomicBreaks_files/figure-html/oxford_plots-2.png)

The plots are `ggplot2` objects that can be further customised. Also,
when there is only one sequence levels in the *target* or *query*
genomes, their name is displayed, and addition of numeric scales show
meaningful coordinates.

``` r

makeOxfordPlots(gb |> filter(seqnames        == "chrI",
                             seqnames(query) == "NC_047487.1")) +
  scale_x_continuous() + scale_y_continuous() +
  theme_bw() +
  theme(legend.position="none") +
  ggtitle("sacCer3 vs sacPar “Oxford” plot")
```

    ## Scale for x is already present.
    ## Adding another scale for x, which will replace the existing scale.
    ## Scale for y is already present.
    ## Adding another scale for y, which will replace the existing scale.

![](GenomicBreaks_files/figure-html/custom_oxford_plots-1.png)

Pass `type = 'none'` to receive a `ggplot` object with no layer, that
you can customise at wish.

To explore a plot interactively, convert it with
[`oxfordPlotToPlotly()`](https://oist.github.io/GenomicBreaks/reference/oxfordPlotToPlotly.md),
which uses the *plotly* package: one can then zoom on a region, and read
the coordinates of an alignment by pointing at it.

``` r

makeOxfordPlots(gb) |> oxfordPlotToPlotly()
```

See
[`vignette("OxfordPlots", package = "GenomicBreaks")`](https://oist.github.io/GenomicBreaks/articles/OxfordPlots.md)
for more on exploring alignments with these plots, and on preparing them
for publication.

### Genomic sequences

You can retrieve the genomic sequences of the ranges in the `GBreaks`
objects provided that a `BSgenome` packages are available and were
indicated at load time.

``` r

getSeq(gb)
```

    ## DNAStringSet object of length 505:
    ##        width seq
    ##   [1]   4151 GTTTAGAATACTAGAATGATAACTGCATTCGG...TTTGCATCTTGGCTGCAAAGAAGAATGAATCG
    ##   [2]    626 TTACAAACTTTATGTTTTTAGGTGTATTTGCA...CTTGGTGTTGCCAGTTTCGGATACAGAAACAA
    ##   [3]   1158 AGAAGATGACAAACTGGATGAGATGGCAGTAG...ACAATGATGGTCTCATCAGTTGGCAAACCATT
    ##   [4]   2851 TCCATGGCTCAGTTGTAGTTATGGCAGTAGTG...ACAATGAAAATCAGTTCATGGAATAGTTGCCT
    ##   [5]    671 AAATCATTGACAGGGCATGAGTTACGTCAATC...TCAAGGCATTTATCGTTCAAAATGGCGATCAT
    ##   ...    ... ...
    ## [501]    832 TATATATTATGTATAAACAATAGAGAATATTG...ATATTATAAATATATATATATATATAAATATT
    ## [502]    376 TATATATTATTAATATATTAAATTTTATAATA...ATTAATTAATATTTTATAATAAATAAATAAAA
    ## [503]   6991 TTATTATTATATTTTTTTTAATAAAGGAAAAT...CTTTTAATAATATTCTTTTATTCTTTATTATT
    ## [504]   2667 TATATATTATGTATTATTATATAAATATATAT...TATACGTAGTCTTCTACTGATGAGGAGTCTAA
    ## [505]   4861 AAAATAAAAATATATATATATATATAAATGAT...GAAATATGCTTAATTATAATATAATATCCATA

### Trivial transpositions

#### Definitions

Remember that we are working with one-to-one alignments. Therefore
deletions, insertions and as a consequence copy number variations, are
not in the aligned regions. Nevertheless, we can detect transpositions:
changes of position of a region, on the same sequence or on another one,
whatever their mechanism. We define them by alignment pairs that
interrupt the colinearity between two other pairs, and that are not
inversions.

#### Representation

The transposition below, to another sequence of the *query* genome:

    ┌──────────────┬──────────────┬──────────────┐
    │ chrA:101-200 │ chrA:201-300 │ chrA:301-400 │ (Target genome)
    └──────────────┴──────────────┴──────────────┘
          +               +             +         (Alignment direction)
    ┌──────────────┬──────────────┬──────────────┐
    │ chrB:101-200 │ chrC:201-300 │ chrB:301-400 │ (Query genome)
    └──────────────┴──────────────┴──────────────┘

Is represented as:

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

plotApairOfChrs(exampleTranslocation)
```

![](GenomicBreaks_files/figure-html/ideal_insertions-1.png)

See
[`vignette("StructuralVariants", package = "GenomicBreaks")`](https://oist.github.io/GenomicBreaks/articles/StructuralVariants.md)
for other examples of transpositions.

Note also that *without an outgroup it is not possible to know in which
genome the move happened*.

#### Detection

[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
reports each moved range as a structural variant of type `Tra`. When two
neighbouring ranges are exchanged, either of them can be seen as moved:
the smaller one is reported, or both as one structural variant
(`Tra B A`) when they have the same size.

``` r

findSVs(exampleTranslocation)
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

sv <- findSVs(coa)
table(sv$type)
```

    ## 
    ## Inv Tra Unx 
    ##   4  11   0

``` r

sv[sv$type == "Tra"]
```

    ## GBreaks object with 11 ranges and 7 metadata columns:
    ##        seqnames          ranges strand |                     query     score
    ##           <Rle>       <IRanges>  <Rle> |                 <GRanges> <integer>
    ##    [1]     chrI   184533-184781      + | NC_047487.1:176430-176696       249
    ##    [2]   chrIII   168783-168938      + | NC_047502.1:817100-817243       156
    ##    [3]   chrIII   291922-292099      + |   NC_047489.1:41186-41348       178
    ##    [4]    chrIV 1516217-1516645      + | NC_047502.1:898232-898635       429
    ##    [5]     chrV     63460-63638      + | NC_047489.1:317457-317639       179
    ##    [6]   chrVII   402974-403256      + | NC_047487.1:179771-180020       283
    ##    [7]    chrIX   174577-175111      + | NC_047495.1:318220-318793       535
    ##    [8]    chrIX   300905-301573      - | NC_047502.1:665227-665887       669
    ##    [9]   chrXIV   525174-525269      + | NC_047501.1:831810-831906        96
    ##   [10]   chrXIV   777507-778973      - |   NC_047491.1:15022-16471      1467
    ##   [11]    chrXV   969434-970268      - | NC_047501.1:953757-954546       835
    ##            type        name
    ##        <factor> <character>
    ##    [1]      Tra       Tra A
    ##    [2]      Tra       Tra A
    ##    [3]      Tra       Tra A
    ##    [4]      Tra       Tra A
    ##    [5]      Tra       Tra A
    ##    [6]      Tra       Tra A
    ##    [7]      Tra       Tra A
    ##    [8]      Tra       Tra a
    ##    [9]      Tra       Tra A
    ##   [10]      Tra       Tra a
    ##   [11]      Tra       Tra a
    ##                                                               tbreaks
    ##                                                         <GRangesList>
    ##    [1]       chrI:184524-184532,chrI:184782-185342,chrI:187500-187501
    ##    [2] chrIII:168385-168782,chrIII:168939-170003,chrXVI:844333-856880
    ##    [3]                      chrIII:291180-291921,chrIII:292100-292922
    ##    [4]                    chrIV:1513609-1516216,chrIV:1516646-1519643
    ##    [5]         chrIII:289689-290312,chrV:61974-63459,chrV:63639-64319
    ##    [6]   chrI:189196-189812,chrVII:401624-402973,chrVII:403257-405468
    ##    [7]    chrIX:174574-174576,chrIX:175112-175209,chrIX:324381-325896
    ##    [8]   chrIX:300838-300904,chrIX:301574-301573,chrXVI:687960-689553
    ##    [9]  chrXIV:519163-525173,chrXIV:525270-525411,chrXV:854278-855060
    ##   [10]     chrV:18434-18638,chrXIV:772692-777506,chrXIV:778974-778975
    ##   [11]    chrXV:968850-969433,chrXV:970269-976412,chrXV:980863-981029
    ##                                                                              qbreaks
    ##                                                                        <GRangesList>
    ##    [1] NC_047487.1:169505-170367,NC_047487.1:174402-176429,NC_047487.1:176697-177292
    ##    [2] NC_047489.1:195978-197503,NC_047502.1:816913-817099,NC_047502.1:817244-817360
    ##    [3]                                                     NC_047489.1:319065-320893
    ##    [4]                                                   NC_047490.1:1473088-1474592
    ##    [5]   NC_047489.1:317419-317456,NC_047489.1:317640-318193,NC_047491.1:59994-60408
    ##    [6]        NC_047487.1:179770,NC_047487.1:180021-180060,NC_047493.1:399427-406195
    ##    [7] NC_047495.1:168929-175338,NC_047495.1:317483-318219,NC_047495.1:318794-318860
    ##    [8] NC_047495.1:293831-294644,NC_047502.1:665216-665226,NC_047502.1:665888-666788
    ##    [9] NC_047500.1:522561-522647,NC_047501.1:831457-831809,NC_047501.1:831907-832988
    ##   [10]     NC_047491.1:10806-15021,NC_047491.1:16472-16625,NC_047500.1:762711-768250
    ##   [11] NC_047501.1:947264-948878,NC_047501.1:953467-953756,NC_047501.1:954547-954546
    ##            index
    ##        <IRanges>
    ##    [1]         2
    ##    [2]        13
    ##    [3]        16
    ##    [4]        21
    ##    [5]        28
    ##    [6]        37
    ##    [7]        46
    ##    [8]        48
    ##    [9]        62
    ##   [10]        64
    ##   [11]        73
    ##   -------
    ##   seqinfo: 17 sequences (1 circular) from sacCer3 genome

``` r

plotApairOfChrs(coa, chrT = "chrI", xlim = gb2xlim(coa[2:4]))
```

![](GenomicBreaks_files/figure-html/detect_trivial_insertions-1.png)

### Trivial inversions

See
[`vignette("StructuralVariants", package = "GenomicBreaks")`](https://oist.github.io/GenomicBreaks/articles/StructuralVariants.md)
for definitions.

#### Number of trivial inversions

More inversions are found after coalescing colinear blocks because of
situations where `+ - +` was `+ - - +` before collapsing.

``` r

inv <- sv[sv$name %in% "Inv a"]   # Inversions of one range between two flanks
inv
```

    ## GBreaks object with 4 ranges and 7 metadata columns:
    ##       seqnames        ranges strand |                     query     score
    ##          <Rle>     <IRanges>  <Rle> |                 <GRanges> <integer>
    ##   [1]   chrIII 149866-151360      - | NC_047489.1:178201-178974      1495
    ##   [2]   chrVII 112352-121552      - | NC_047493.1:111748-121071      9201
    ##   [3]   chrVII 823466-828795      - | NC_047493.1:792155-797486      5330
    ##   [4]     chrX 355632-374591      - | NC_047496.1:353062-371883     18960
    ##           type        name                                   tbreaks
    ##       <factor> <character>                             <GRangesList>
    ##   [1]      Inv       Inv a chrIII:149406-149865,chrIII:151361-151967
    ##   [2]      Inv       Inv a chrVII:110709-112351,chrVII:121553-122253
    ##   [3]      Inv       Inv a chrVII:811238-823465,chrVII:828796-828908
    ##   [4]      Inv       Inv a     chrX:354005-355631,chrX:374592-374937
    ##                                                   qbreaks     index
    ##                                             <GRangesList> <IRanges>
    ##   [1] NC_047489.1:177148-178200,NC_047489.1:178975-179583        11
    ##   [2] NC_047493.1:110231-111747,NC_047493.1:121072-121491        35
    ##   [3] NC_047493.1:791336-792154,NC_047493.1:797487-799043        39
    ##   [4] NC_047496.1:351097-353061,NC_047496.1:371884-373078        53
    ##   -------
    ##   seqinfo: 17 sequences (1 circular) from sacCer3 genome

``` r

for (i in seq_along(inv)) {
  window <- inv$index[i] + 1   # The inverted range and its flanks
  plotApairOfChrs(coa[start(window):end(window)])
}
```

![](GenomicBreaks_files/figure-html/detect_trivial_invertions-1.png)![](GenomicBreaks_files/figure-html/detect_trivial_invertions-2.png)![](GenomicBreaks_files/figure-html/detect_trivial_invertions-3.png)![](GenomicBreaks_files/figure-html/detect_trivial_invertions-4.png)

## Classification of the genomic regions of a genome by alignment properties.

We can classify aligned genomic regions as *isolated* or *collinear*,
and unaligned regions as *breakpoint* or *bridge* regions. The *bridge*
regions are always flanked by *collinear alignments* and the *isolated
alignments* are always flanked by *breakpoint regions*.

``` r

wgo <- wholeGenomeClassification(gb, coa)
wgo
```

    ## GRanges object with 981 ranges and 1 metadata column:
    ##         seqnames      ranges strand |                type
    ##            <Rle>   <IRanges>  <Rle> |            <factor>
    ##     [1]     chrI  5860-10010      + | collinear alignment
    ##     [2]     chrI 10011-11156      + | bridge region      
    ##     [3]     chrI 11157-11782      + | collinear alignment
    ##     [4]     chrI 11783-25370      + | bridge region      
    ##     [5]     chrI 25371-26528      + | collinear alignment
    ##     ...      ...         ...    ... .                 ...
    ##   [977]     chrM 69178-76168      + | collinear alignment
    ##   [978]     chrM 76169-77355      * | breakpoint region  
    ##   [979]     chrM 77356-80022      + | collinear alignment
    ##   [980]     chrM 80023-80918      + | bridge region      
    ##   [981]     chrM 80919-85779      + | collinear alignment
    ##   -------
    ##   seqinfo: 17 sequences (1 circular) from sacCer3 genome

``` r

table(wgo$type)
```

    ## 
    ##  isolated alignment collinear alignment   breakpoint region       bridge region 
    ##                  46                 459                  70                 406
