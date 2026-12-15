# Oxford plots for exploration and for presentation

``` r

library("GenomicBreaks") |> suppressPackageStartupMessages()
library("ggplot2")
```

An Oxford plot draws each alignment between two genomes as a line: its
position along the horizontal axis is its position in the *target*
genome, and its position along the vertical axis is its position in the
*query* genome.
[`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
makes such plots from `GBreaks` objects.

The same plot serves two purposes that ask for different things. To
*explore* an alignment, every detail must be available: each alignment,
its coordinates, and a way to look closer. To *present* it, in a
manuscript, on slides or on a poster, the figure must show the
organisation of the genomes at a glance, in a file that drawing
programs, publishers and printers handle without trouble. This vignette
covers the two cases in turn.

## Example data

The examples use a simulated alignment of two genomes of 100 Mb, in
which the *query* genome differs from the *target* genome by an
inversion, a segment moved to another chromosome, and a chromosome
sequenced in the opposite orientation. A tenth of the alignments are
short and isolated.

Code of the simulation

``` r

set.seed(2026)
chromosomes <- c(chr1 = 40e6, chr2 = 34e6, chr3 = 26e6)

# Alignments of about 1.5 kb, about 1.5 kb apart, along a chromosome
alignedBlocks <- function(name, length) {
  n     <- length / 2500
  width <- 100 + round(rexp(n, 1 / 1400))
  end   <- cumsum(width + 10 + round(rexp(n, 1 / 1490)))
  keep  <- end <= length
  GRanges(name, IRanges(end = end[keep], width = width[keep]), strand = "+",
          seqlengths = chromosomes)
}
target <- do.call(c, unname(Map(alignedBlocks, names(chromosomes), chromosomes)))

# The query genome has the same sequences, named chrI to chrIII, ...
query <- GRanges(c(chr1 = "chrI", chr2 = "chrII", chr3 = "chrIII")[as.character(seqnames(target))],
                 ranges(target),
                 seqlengths = c(chrI = 40e6, chrII = 35.2e6, chrIII = 26e6))
# (ranges in the opposite order between the first start and the last end)
mirror <- function(x) IRanges(min(start(x)) + max(end(x)) - end(x), width = width(x))
# ... with an inversion of 5 Mb in chrII, ...
inverted <- as.logical(seqnames(target) == "chr2" & start(target) > 12e6 & end(target) < 17e6)
ranges(query)[inverted]  <- mirror(ranges(query)[inverted])
strand(target)[inverted] <- "-"
# ... 1.2 Mb of chrI moved to the end of chrII, ...
moved <- as.logical(seqnames(target) == "chr1" & start(target) > 30e6 & end(target) < 31.2e6)
query[moved] <- GRanges("chrII", shift(ranges(query)[moved], 4e6), seqinfo = seqinfo(query))
# ... and chrIII reverse-complemented.
opposite <- as.logical(seqnames(target) == "chr3")
ranges(query)[opposite]  <- mirror(ranges(query)[opposite])
strand(target)[opposite] <- "-"

# Isolated alignments of 200 bases: each one is in a gap between two blocks,
# on each genome.
inGaps <- function(gr, n) {
  gap <- gaps(gr, ignore.strand = TRUE)
  gap <- sample(gap[width(gap) >= 220 & start(gap) > 1], n)
  resize(narrow(gap, start = 11), 200)
}
isolated <- GBreaks(target = inGaps(target, 3500), query = inGaps(query, 3500))
strand(isolated) <- sample(c("+", "-"), 3500, replace = TRUE)

gb <- sort(c(GBreaks(target = target, query = query), isolated), ignore.strand = TRUE)
```

``` r

gb
```

    ## GBreaks object with 36802 ranges and 1 metadata column:
    ##           seqnames            ranges strand |                    query
    ##              <Rle>         <IRanges>  <Rle> |                <GRanges>
    ##       [1]     chr1         3046-3701      + |           chrI:3046-3701
    ##       [2]     chr1         4203-4460      + |           chrI:4203-4460
    ##       [3]     chr1         4915-7124      + |           chrI:4915-7124
    ##       [4]     chr1         8150-9419      + |           chrI:8150-9419
    ##       [5]     chr1         9667-9921      + |           chrI:9667-9921
    ##       ...      ...               ...    ... .                      ...
    ##   [36798]     chr3 25994746-25995353      - |         chrIII:4640-5247
    ##   [36799]     chr3 25995563-25996088      - |         chrIII:3905-4430
    ##   [36800]     chr3 25996099-25996298      + | chrIII:25022141-25022340
    ##   [36801]     chr3 25996893-25997337      - |         chrIII:2656-3100
    ##   [36802]     chr3 25998208-25998569      - |         chrIII:1424-1785
    ##   -------
    ##   seqinfo: 3 sequences from an unspecified genome

## Plotting for exploration

### The complete plot

By default,
[`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
draws every alignment, puts the sequences of the *query* genome in the
order that best follows the diagonal, and reverse-complements those that
are aligned in the opposite orientation: their names are followed by
`(-)`. The colour is the strand of the alignments in the plot, that is,
after this reverse-complementation.

``` r

makeOxfordPlots(gb)
```

![](OxfordPlots_files/figure-html/complete_plot-1.png)

The three chromosomes follow the diagonal. The line on the other strand
in `chr2` is the inversion, and the short line off the diagonal, between
`chr1` and `chrII`, is the segment that moved. The dots everywhere else
are the isolated alignments.

`diag = FALSE` plots the sequences as they are in the object. `col`
selects what the colour shows (`strand`, `seqnames` or `score`), and
`type = "point"` plots a point at the start of each alignment instead of
a line.

### Interactive plots

[`oxfordPlotToPlotly()`](https://oist.github.io/GenomicBreaks/reference/oxfordPlotToPlotly.md)
converts a plot to an interactive one, with the *plotly* package: drag
the pointer to zoom on a region, double-click to come back, and point at
an alignment to read its coordinates in the object. Once the view is too
narrow to show the names of two sequences, the axes show positions in
the sequences instead.

``` r

makeOxfordPlots(gb, resolution = 2000) |> oxfordPlotToPlotly()
```

The plot above was made with `resolution = 2000`, which replaces the
alignments that would be indistinguishable in an image of 2,000 pixels
by single lines (see [Simplification](#simplification) below). The text
of such a line gives the ranges that its alignments span and their
number. This makes the interactive plot of whole genomes lighter: 3,505
lines here, instead of 36,802. Without `resolution`, each alignment is
in the plot with its own text, which suits smaller objects such as the
regions extracted in the next section.

In the interactive plot, the ends of the lines are not round: the
isolated alignments, which are dots in the plot above, are faint until
one zooms on them.

[`htmlwidgets::saveWidget()`](https://rdrr.io/pkg/htmlwidgets/man/saveWidget.html)
saves an interactive plot as a web page, to open in a web browser or to
share:

``` r

p <- makeOxfordPlots(gb, resolution = 2000) |> oxfordPlotToPlotly()
htmlwidgets::saveWidget(p, "oxford.html", title = "Oxford plot")
```

By default (`selfcontained = TRUE`), the page includes the JavaScript
libraries that display it: it is a single file, which opens without
network access. This needs *pandoc*, which comes with RStudio. For the
plot above, the file is about 4 MB, mostly the libraries. With
`selfcontained = FALSE`, the libraries are written in a folder beside
the page (`libdir`, by default `oxford_files` here), which has to be
kept with it.

### Looking closer

Zooming in an interactive plot shows a region, but does not give an
object that other functions can use.
[`zoomOn()`](https://oist.github.io/GenomicBreaks/reference/zoomOn.md)
extracts the alignments of a region, and
[`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
finds regions worth looking at: it finds the structural variants,
removes them, and searches again in what remains, as removing a
structural variant can reveal a larger one.

``` r

sv <- iterateSVs(gb)
table(sv$type)
```

    ## 
    ##  Inv  Tra  Unx 
    ##    1 3501    0

``` r

# The widest structural variants
sv[order(score(sv), decreasing = TRUE), c("score", "type", "name")] |> head(3)
```

    ## GBreaks object with 3 ranges and 3 metadata columns:
    ##       seqnames            ranges strand |     score     type        name
    ##          <Rle>         <IRanges>  <Rle> | <integer> <factor> <character>
    ##   [1]     chr2 12002014-16996244      - |   4994231      Inv       Inv a
    ##   [2]     chr1 30001342-31197319      + |   1195978      Tra       Tra A
    ##   [3]     chr1       38472-38671      - |       200      Tra       Tra a
    ##   -------
    ##   seqinfo: 3 sequences from an unspecified genome

The inversion and the moved segment are found, as well as each isolated
alignment, which is a short segment at a different place in the other
genome. What remains once they are removed is one range per chromosome.

``` r

metadata(sv)$remaining
```

    ## GBreaks object with 3 ranges and 2 metadata columns:
    ##       seqnames        ranges strand |                query     score
    ##          <Rle>     <IRanges>  <Rle> |            <GRanges> <integer>
    ##   [1]     chr1 3046-39999654      + |   chrI:3046-39999654  39996609
    ##   [2]     chr2 1371-33999662      + |  chrII:1371-33999662  33998292
    ##   [3]     chr3 1424-25998569      - | chrIII:1424-25998569  25997146
    ##   -------
    ##   seqinfo: 3 sequences from an unspecified genome

To look at the inversion, extract its region. Pass the complete object
as `diag`, so that the sequences of the region have the orientation that
they have in the plot of the genomes: a *query* sequence that is alone
in a plot is not reverse-complemented otherwise.

``` r

inversion <- sv[sv$type == "Inv"]
zoomOn(gb, inversion, expand = 0.2) |> makeOxfordPlots(diag = gb)
```

![](OxfordPlots_files/figure-html/zoom-1.png)

See
[`vignette("FindingStructuralVariants", package = "GenomicBreaks")`](https://oist.github.io/GenomicBreaks/articles/FindingStructuralVariants.md)
for the names of the structural variants and for their breakpoint
regions.

### Hiding the isolated alignments

[`keepLinked()`](https://oist.github.io/GenomicBreaks/reference/keepLinked.md)
removes the alignments that have no neighbour on both genomes. It is the
method of the `maf-linked` program of
[LAST](https://gitlab.com/mcfrith/last): an alignment is kept when it
belongs to a group of at least three alignments that follow each other
closely on both genomes, whatever their orientation (see
[`?keepLinked`](https://oist.github.io/GenomicBreaks/reference/keepLinked.md)
for the details). According to the documentation of `maf-linked`, this
removes alignments between non-homologous insertions of homologous
transposons.

``` r

linked <- keepLinked(gb)
length(gb)
```

    ## [1] 36802

``` r

length(linked)
```

    ## [1] 33302

``` r

makeOxfordPlots(linked)
```

![](OxfordPlots_files/figure-html/linked-1.png)

The moved segment is kept, as its alignments are neighbours of each
other.

## Plotting for presentation

### What the dots represent

The lines of the plot have round ends, so that an alignment is visible
however short it is: it is drawn at least as a dot of the width of the
lines. With the default `size`, a line is 0.75 mm wide. In a plot where
these genomes of 100 Mb are 12 cm long, 0.75 mm is 625 kb: the isolated
alignments of 200 bases are drawn about 3,100 times longer than they
are. This is what one wants when most alignments are short, as between
distant genomes, where nothing would be visible otherwise. Between
closely related genomes, it gives to alignments that cover 1.4 % of the
aligned bases, in this example, most of the ink of the figure.

There are two ways to remove them. Both change what the figure shows,
and belong in its legend.

- [`keepLinked()`](https://oist.github.io/GenomicBreaks/reference/keepLinked.md),
  as above, removes the alignments that have no neighbour. The choice
  does not depend on the size of the figure.
- The `minPixels` argument of
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
  removes the lines that are shorter than a number of pixels of a given
  `resolution`, once the lines that follow each other are merged (see
  below). With `minPixels = 1` and a resolution of 10,000 pixels, the
  lines shorter than 10.12 kb are removed here. The choice only depends
  on what can be seen, but it also removes the short alignments that are
  not isolated when they are too far from each other to be merged: do
  not use it when the plot is mostly made of dots.

``` r

makeOxfordPlots(gb, resolution = 1e4, minPixels = 1)
```

![](OxfordPlots_files/figure-html/no_dots-1.png)

### Simplification

A vector format (SVG, PDF) records each line. With tens of thousands of
alignments, the files are heavy, and drawing programs become slow,
although most lines can not be told apart: here, the alignments are 1.5
kb long and 1.5 kb apart on average, when the width of a line is several
hundred kilobases.

`resolution` is the number of pixels of the longest axis in the largest
rendering of the figure that one has in mind. The alignments that are on
the same diagonal, to the nearest pixel, and separated by gaps shorter
than one pixel, are then replaced by one line from the start of the
first to the end of the last. The lines that are not merged are not
changed, and the new lines pass at less than one pixel of the ones that
they replace. A resolution of 10,000 pixels is enough for a figure of 18
cm printed at 1,400 pixels per inch, or enlarged to the width of a
poster of A0 format (84 cm) at 300 pixels per inch.

The lines of the simplified plot can look thinner than the ones of the
complete plot in images of low resolution. They have the same width, but
in the complete plot thousands of short lines overlap, and the smoothing
of their edges adds up.

``` r

plots <- list(
  "complete"                   = makeOxfordPlots(gb),
  "simplified"                 = makeOxfordPlots(gb, resolution = 1e4),
  "linked, simplified"         = makeOxfordPlots(linked, resolution = 1e4),
  "simplified, minPixels = 1"  = makeOxfordPlots(gb, resolution = 1e4, minPixels = 1))
sapply(plots, \(p) nrow(p$data))
```

    ##                  complete                simplified        linked, simplified 
    ##                     36802                      3544                        44 
    ## simplified, minPixels = 1 
    ##                        44

Most of the lines that remain after the simplification are the isolated
alignments, which can not be merged with anything: removing them is what
makes the figure light.

### Saving the figure

The size of the file also depends on the graphics device that writes it.
The table below gives the size, in megabytes, of the four plots saved in
a figure of 18 cm by 15 cm with four devices.

``` r

megabytes <- function(plot, extension, device = NULL) {
  file <- tempfile(fileext = paste0(".", extension))
  on.exit(unlink(file))
  ggsave(file, plot, device = device, width = 18, height = 15, units = "cm")
  file.size(file) / 1e6
}
sizes <- data.frame(
  lines     = sapply(plots, \(p) nrow(p$data)),
  svglite   = sapply(plots, megabytes, "svg"),
  svg       = sapply(plots, megabytes, "svg", grDevices::svg),
  pdf       = sapply(plots, megabytes, "pdf"),
  cairo_pdf = sapply(plots, megabytes, "pdf", grDevices::cairo_pdf))
knitr::kable(sizes, digits = 2, format.args = list(big.mark = ","))
```

|                           |  lines | svglite |  svg |  pdf | cairo_pdf |
|:--------------------------|-------:|--------:|-----:|-----:|----------:|
| complete                  | 36,802 |    3.74 | 8.59 | 0.24 |      0.35 |
| simplified                |  3,544 |    0.37 | 0.86 | 0.04 |      0.05 |
| linked, simplified        |     44 |    0.01 | 0.05 | 0.01 |      0.01 |
| simplified, minPixels = 1 |     44 |    0.01 | 0.05 | 0.01 |      0.01 |

For SVG files:

- Use the *svglite* package, which is what `ggsave("figure.svg")` does.
  It writes about 100 bytes per line, with coordinates rounded to 0.01
  point (3.5 µm). The [`svg()`](https://rdrr.io/r/grDevices/cairo.html)
  device of R writes more than twice as much per line.
- *svglite* writes text as text, which stays editable, and which is
  drawn with the fonts of the computer where the file is opened.
  [`svg()`](https://rdrr.io/r/grDevices/cairo.html) converts each letter
  to a shape, which looks the same everywhere and can not be edited as
  text.
- In R Markdown, select it with the chunk option `dev = "svglite"`.
- A file whose name ends with `.svgz` is compressed by *svglite*, and is
  several times smaller. Inkscape opens such files; check that the
  people or the systems that will receive them do too.

For PDF files, the difference between devices is smaller, as PDF files
are compressed. [`pdf()`](https://rdrr.io/r/grDevices/pdf.html) writes
smaller files than
[`cairo_pdf()`](https://rdrr.io/r/grDevices/cairo.html), and does not
embed its fonts: it refers to the standard fonts that every PDF reader
provides. [`cairo_pdf()`](https://rdrr.io/r/grDevices/cairo.html) embeds
the fonts that it uses, which some publishers require.

Whatever the format, the number of lines matters beyond the size of the
file, as a program has to draw each of them every time the figure is
displayed.

### Larger alignments

The simulated genomes are small. The same measurements on a one-to-one
alignment of two fish genomes of 0.9 Gb, in 149,217 alignments (not
distributed with the package), in a figure of 18 cm by 18 cm:

|                           |   lines | svglite |   svg |  pdf | cairo_pdf |
|:--------------------------|--------:|--------:|------:|-----:|----------:|
| complete                  | 149,217 |   15.23 | 34.89 | 0.52 |      0.80 |
| simplified                |  26,177 |    2.69 |  6.29 | 0.22 |      0.27 |
| linked, simplified        |   3,017 |    0.34 |  0.82 | 0.04 |      0.05 |
| simplified, minPixels = 1 |   1,271 |    0.16 |  0.42 | 0.02 |      0.03 |

Sizes in megabytes, with R 4.5.3, ggplot2 4.0.3 and svglite 2.2.2. The
simplification took half a second. Converting the *svglite* file to an
image with librsvg took 2.7 s for the complete plot and 0.6 s for the
simplified one.

[`keepLinked()`](https://oist.github.io/GenomicBreaks/reference/keepLinked.md)
removed 24,657 alignments, which cover 2.9 % of the aligned bases. It
does not remove every dot. Counting as isolated the lines that are
shorter than one pixel and more than two pixels away from every longer
line, the simplified plot has 23,227 isolated dots, of which 495 remain
after
[`keepLinked()`](https://oist.github.io/GenomicBreaks/reference/keepLinked.md)
with its default values, and 81 with `count = 10`: they belong to groups
of alignments that are near each other. `minPixels = 1` removes them
all.

### In short

``` r

# Exploration: every alignment, with its coordinates
makeOxfordPlots(gb) |> oxfordPlotToPlotly()

# Presentation: without the isolated alignments, simplified for the largest
# size at which the figure will be seen, in a light vector file
p <- keepLinked(gb) |> makeOxfordPlots(resolution = 1e4)
# The same, without the lines that are still shorter than one pixel
p <- keepLinked(gb) |> makeOxfordPlots(resolution = 1e4, minPixels = 1)
ggsave("figure.svg", p, width = 18, height = 15, units = "cm")
ggsave("figure.pdf", p, width = 18, height = 15, units = "cm")
```
