# Changelog

## GenomicBreaks 0.26.0

- New
  [`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  function (experimental), which finds structural variants by matching
  patterns and reports them as ranges instead of flags: a `GBreaks`
  object with one range per structural variant, covering its rearranged
  ranges on both genomes, on the strand of these ranges, as in any
  `GBreaks` object (for an inversion, the strand opposite to its
  flanks). Each structural variant is an inversion or a transposition
  (`type` `Inv` or `Tra`), and has a short name made of the kind of
  pattern in which it was found and of the pattern of the rearranged
  ranges (`Inv a`, `Dbl b c A`, `Tra A`…), and the regions where its
  breakpoints can be on each genome (`tbreaks` and `qbreaks`, of width
  zero when two ranges are adjacent). Twin, double and triple inversions
  (`Twi`, `Dbl` and `Tpl` patterns) are resolved into their two or three
  inversions: each is one structural variant of type `Inv`, named after
  the pattern, with its own breakpoint regions and, on each genome, the
  range between them. The inversions of one pattern share their `index`,
  the rearranged ranges of the pattern, and each of them has two
  breakpoint regions on each genome, unless two inversions share a
  breakpoint (`Twi a b` and 8 of the `Tpl` patterns). Of two exchanged
  ranges, either of which can be seen as moved over the other, the
  smaller one is reported; two exchanged neighbours of the same size are
  one structural variant (`Tra B A`). A moved range that is larger than
  the ranges between its two places is not reported. A moved range seen
  at two places whose flanks are on opposite strands is named `Tra Aa`:
  it has the orientation of its flanks at one place only.
  [`removeSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  removes the rearranged ranges of the structural variants and coalesces
  the rest (given the structural variants of
  [`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md),
  it removes the ranges that lie within them on the *target* genome, for
  instance to plot an alignment without its unexplained structural
  variants), and
  [`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  repeats both steps until none is found, which reveals the structural
  variants that contain others. The `score` of a structural variant is
  its width on the *target* genome. The new vignette *Finding structural
  variants* explains the approach.
- [`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  can iterate at several `scales`: before the iterations of each scale,
  the ranges that remain and are narrower than the scale on either
  genome are dropped, unless they are alone on their sequence on both
  genomes (they then keep no ranges apart), and the rest is coalesced.
  Short alignments that match no pattern otherwise keep larger ranges
  apart and hide the structural variants that they form. The `scale`
  column gives the scale at which each structural variant was found.
  Each dropped range is reported as an *unexplained* structural variant
  (type and name `Unx`, `iteration` 0), with the ranges and the strand
  of the dropped range, and with the regions between it and its
  neighbours on each genome as breakpoint regions; `Unx` is the third
  level of the `type` column. The default scales, 0, 250, 500, 1000,
  2000, 4000 and 8000 bases, are experimental; `scales = 0` drops
  nothing.
- [`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md),
  [`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  and
  [`findWindows()`](https://oist.github.io/GenomicBreaks/reference/findWindows.md)
  warn when ranges overlap on either genome: their patterns are those of
  a one-to-one alignment, and two ranges that overlap, as in a
  one-to-many or many-to-one alignment, are not seen as neighbours.
- New
  [`zoomOn()`](https://oist.github.io/GenomicBreaks/reference/zoomOn.md)
  function, which subsets a `GBreaks` object to a region of both
  genomes, such as a structural variant and its surroundings, and cuts
  the alignments at the borders of the region, so that the plot
  functions show the structural variant in the alignments in which it
  was found, or in the original ones. Several structural variants on one
  pair of sequences are merged into one region with
  [`range()`](https://rdrr.io/r/base/range.html). It warns when a
  sequence of the region is not a sequence of the object on the same
  genome.
- New
  [`findWindows()`](https://oist.github.io/GenomicBreaks/reference/findWindows.md)
  function (experimental), for a bottom-up look at the patterns of an
  object: it reports every window of consecutive ranges that starts and
  ends with colinear flanks, has no colinear neighbours and contains no
  smaller window, whatever its pattern, as a `GBreaks` object with the
  `pattern` of each window (`X a b c Y`), its `name` when the pattern is
  in the list of
  [`structuralVariantPatterns()`](https://oist.github.io/GenomicBreaks/reference/structuralVariantPatterns.md),
  and its junctions on each genome. Tabulating the patterns tells which
  ones recur without being in the list.
- New
  [`breakpointsInInversions()`](https://oist.github.io/GenomicBreaks/reference/breakpointsInInversions.md)
  function (experimental), which counts, for each structural variant,
  its breakpoint regions that fall in another inversion. Summed over the
  inversions found by
  [`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md),
  it tells how often inversions are nested or overlap, whatever the
  patterns (`Twi`, `Dbl`, `Tpl`) in which they were found.
- New
  [`structuralVariantPatterns()`](https://oist.github.io/GenomicBreaks/reference/structuralVariantPatterns.md)
  function, which lists the 30 patterns that
  [`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  matches in windows of consecutive ranges. 26 of them are patterns of
  three overlapping inversions (`Tpl`) on 4 or 5 central ranges,
  enumerated by `data-raw/StructuralVariantPatterns.R` under the rule
  that a transposition counts as one rearrangement, like an inversion.
  Its `inversions` column gives the central ranges that each inversion
  of a pattern spans on the *target* genome (`A-B` and `B-C` for the two
  inversions of `Dbl b c A`); the same script computes them from the
  shortest series of inversions that give the pattern.
- **Breaking change:** the functions that flagged structural variants,
  and those that showed, filtered or removed the flagged ranges, are
  removed: `flagInversions()`, `flagDoubleInversions()`,
  `flagTwinInversions()`, `flagTranslocations()`, `flagAll()`,
  `showInversions()`, `showTranslocations()`, `filterInversions()`,
  `filterDoubleInversions()`, `filterTranslocations()`,
  `removeInversions()`, `removeDoubleInversions()`,
  `removeTranslocations()`, `flipInversions()` and
  `leftInversionGaps()`.
  [`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  replaces the flag, show and filter functions: its `type` column
  replaces the flags, its `index` column gives the positions of the
  rearranged ranges in the object, and its `tbreaks` and `qbreaks`
  columns replace `leftInversionGaps()`.
  [`removeSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  and
  [`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  replace the remove functions and `flipInversions()`. The flags were on
  the first range of each window (the left flank of an inversion, or the
  range before a moved range), so that the widths of the flagged ranges
  were not those of the structural variants;
  [`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  reports the rearranged ranges.
- **Breaking change:** `flagColinearAlignments()`,
  `filterColinearRegions()` and `flagLongShort()` are removed.
  [`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md)
  merges the runs of colinear ranges,
  [`bridgeRegions()`](https://oist.github.io/GenomicBreaks/reference/bridgeRegions.md)
  maps the unaligned regions between colinear ranges, and
  [`flagPairs()`](https://oist.github.io/GenomicBreaks/reference/flagPairs.md)
  flags the ranges that are colinear with the next one (`Col`).
  `flagLongShort()` transferred an annotation of chromosome arms, which
  [`findOverlaps()`](https://rdrr.io/pkg/IRanges/man/findOverlaps-methods.html)
  does (see the vignette *GenomicBreaks*); its labels were wrong when
  the ranges of the object reached the arms in another order than that
  of the annotation.
- [`flagPairs()`](https://oist.github.io/GenomicBreaks/reference/flagPairs.md)
  classifies each pair of consecutive ranges by the name of the window
  that it forms: `X Y` and `y x` are colinear (`Col`), `X y`, `x Y`,
  `y X` and `Y x` are changes of strand (`Inv`), and `x y` and `Y X` are
  flips (`Flp`). The classes are the same as before, except when *query*
  ranges overlap. It gains a `tol` argument, and a `details` argument
  that adds the name of each window of two ranges (`pairsPattern`).
  Empty objects and objects of one range have the five factor levels.
  Applied to the object that remains after
  [`iterateSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  (`metadata(x)$remaining`), it classifies the junctions that no
  structural variant explains.
- **Breaking change:** the R Markdown templates *Count Features* and
  *Aggregate Results* are removed: they were no longer used. The
  pipeline `plessy_nf_GenomicBreaks` has its own copy of the first one.
- [`inv2UCSCData()`](https://oist.github.io/GenomicBreaks/reference/inv2UCSCData.md)
  finds the inversions with
  [`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md),
  and displays the inversions of one range (`Inv a`).
- [`bridgeRegions()`](https://oist.github.io/GenomicBreaks/reference/bridgeRegions.md)
  finds colinear ranges with the pattern matcher of
  [`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  (windows of two ranges that read `X Y` or `y x`), and computes the
  bridge regions like the breakpoint regions of
  [`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md),
  as the bases between the two ranges of each colinear pair on each
  genome. It ignores the strand of the *query* ranges, and a pair with a
  range on the `*` strand is colinear when one reading of its strand
  makes it colinear: an unstranded range followed in reverse order by a
  range on the plus strand, or in the same order by a range on the minus
  strand, is no longer colinear. The results also differ when *query*
  ranges overlap. When colinear ranges on the `*` strand, or ranges of
  the minus strand with unstranded ranges among them, were in reverse
  order on the *query* genome, each bridge region was paired with the
  wrong region of the *query* genome; this is fixed. An object without
  bridge region gives an empty object with the same columns as the other
  results (`query` only).
- [`GOC()`](https://oist.github.io/GenomicBreaks/reference/GOC.md)
  ignores the strand of the *query* ranges; with `debug = TRUE`, it
  returns only the columns of its own computation.
- [`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md)
  finds colinear ranges with the pattern matcher of
  [`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md)
  (windows of two ranges that read `X Y` or `y x`), and merges each run
  of colinear ranges with [`range()`](https://rdrr.io/r/base/range.html)
  on both genomes. The results are the same, except where it failed: it
  ignores the strand of the *query* ranges, with which it stopped with
  an error or did not merge colinear ranges, and it keeps apart ranges
  that overlap without being colinear, with which it stopped with an
  error (overlapping *target* ranges) or gave them the same merged
  *query* range (overlapping *query* ranges). It is 1.6 to 2 times
  faster.
- [`permutationVectorToGBreaks()`](https://oist.github.io/GenomicBreaks/reference/permutationVectorToGBreaks.md)
  accepts named vectors.
- [`load_genomic_breaks()`](https://oist.github.io/GenomicBreaks/reference/load_genomic_breaks.md)
  warns when a GFF3 file has no row of the requested `type`, and names
  the types that the file has, instead of returning an empty object
  without a message. Some files have their alignment blocks in `match`
  rows only, which the default `type = "match_part"` does not read.
- `GenomicBreaks` now imports `Seqinfo` instead of `GenomeInfoDb`, and
  therefore requires Bioconductor 3.22 or later. The example objects
  need the `Seqinfo` package, where the `Seqinfo` class moved in
  Bioconductor 3.22, but installation on earlier releases did not stop
  for lack of it
  ([\#70](https://github.com/oist/GenomicBreaks/issues/70)). The
  functions that `GenomicBreaks` took from `GenomeInfoDb` are all
  defined in `Seqinfo`, which `GenomeInfoDb` re-exports only
  temporarily.
- New *monkey indices*:
  [`wukong_index()`](https://oist.github.io/GenomicBreaks/reference/monkey_indices.md),
  [`abu_index()`](https://oist.github.io/GenomicBreaks/reference/monkey_indices.md),
  [`albert_index()`](https://oist.github.io/GenomicBreaks/reference/monkey_indices.md),
  [`marcel_index()`](https://oist.github.io/GenomicBreaks/reference/monkey_indices.md),
  [`imo_index()`](https://oist.github.io/GenomicBreaks/reference/monkey_indices.md),
  [`rafiki_index()`](https://oist.github.io/GenomicBreaks/reference/monkey_indices.md),
  [`hanuman_index()`](https://oist.github.io/GenomicBreaks/reference/monkey_indices.md),
  [`jack_index()`](https://oist.github.io/GenomicBreaks/reference/monkey_indices.md),
  [`able_index()`](https://oist.github.io/GenomicBreaks/reference/monkey_indices.md),
  [`mizaru_index()`](https://oist.github.io/GenomicBreaks/reference/monkey_indices.md),
  [`george_index()`](https://oist.github.io/GenomicBreaks/reference/monkey_indices.md)
  and
  [`baker_index()`](https://oist.github.io/GenomicBreaks/reference/monkey_indices.md).
  They are twelve summary statistics that were not designed to represent
  a biological fact: they were retained from a screen of 5,420
  mechanically assembled functions because their values are
  reproducible, structured by phylogeny, different from those of
  shuffled alignments, and not strongly correlated with the existing
  statistics nor with each other. See
  [`?monkey_indices`](https://oist.github.io/GenomicBreaks/reference/monkey_indices.md).
- New vignette *Monkey indices*
  ([`vignette("MonkeyIndices")`](https://oist.github.io/GenomicBreaks/articles/MonkeyIndices.md)),
  which defines the monkey indices and reports how they were selected
  and how they behave on the alignments of the screen. The code of the
  screen is in `inst/scripts/monkey_screen/`.
- [`slidingWindow()`](https://oist.github.io/GenomicBreaks/reference/slidingWindow.md)
  cuts the alignments of all windows in one call instead of one call per
  window (13 s to 0.2 s on the yeast example alignment).
- **Breaking change:**
  [`slidingWindow()`](https://oist.github.io/GenomicBreaks/reference/slidingWindow.md)
  now returns a `GRangesList`, as it already did with `cut = FALSE`,
  instead of a list of `GBreaks` objects.
- Fix
  [`slidingWindow()`](https://oist.github.io/GenomicBreaks/reference/slidingWindow.md),
  which did not cut the *query* ranges of objects loaded by
  [`load_genomic_breaks()`](https://oist.github.io/GenomicBreaks/reference/load_genomic_breaks.md):
  it read the orientation of the alignments on the *query* ranges
  instead of the *target* ranges.
- [`slidingWindow()`](https://oist.github.io/GenomicBreaks/reference/slidingWindow.md)
  accepts objects without a `score` column, and its example runs on the
  lazy-loaded `exampleInversion` object.
- Fix
  [`dist2next()`](https://oist.github.io/GenomicBreaks/reference/dist2next.md),
  which stopped with an error on objects with fewer ranges than `step`,
  including empty ones
  ([\#69](https://github.com/oist/GenomicBreaks/issues/69)). Its
  `GBreaks` method sets its two columns in one assignment (3.7 s to 1.2
  s on 2.26 million ranges), and no longer removes a `dist` column from
  the *query* ranges.
- Fix
  [`orderQuerySeqLevels()`](https://oist.github.io/GenomicBreaks/reference/orderQuerySeqLevels.md)
  and
  [`orderQuerySeqLevels_DF_GR()`](https://oist.github.io/GenomicBreaks/reference/orderQuerySeqLevels.md),
  which used the start of the *target* ranges instead of their midpoint.
- New
  [`orientQuerySeqLevels()`](https://oist.github.io/GenomicBreaks/reference/orientQuerySeqLevels.md)
  function, which tells which *query* sequences to reverse-complement so
  that their alignments follow the diagonal of a pairwise plot. It uses
  the covariance of the coordinates of the aligned bases, so that,
  unlike the orientation of the majority of the aligned bases (as in
  `last-dotplot --strands2=1`), it follows the flanks of inversions that
  are longer than them.
- **Breaking change:** with `diag = TRUE` (the default),
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
  also reverse-complements the *query* sequences that
  [`orientQuerySeqLevels()`](https://oist.github.io/GenomicBreaks/reference/orientQuerySeqLevels.md)
  designates, unless there is only one, and follows their names with
  `(-)` on the axis. The other names are followed by an invisible text
  of the same width, so that the names stay aligned. The *query*
  coordinates and the strands in the data of the plot are those of the
  reverse complements.
- `diag` in
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
  can also be a `GBreaks` object, such as the one from which the plotted
  object was extracted with
  [`zoomOn()`](https://oist.github.io/GenomicBreaks/reference/zoomOn.md):
  the *query* sequences that are reverse-complemented in its plot are
  then reverse-complemented in the new plot too, so that the two can be
  compared.
- **Breaking change:**
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
  colours the alignments by strand by default (`col = "strand"`).
- [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
  no longer uses
  [`aes_string()`](https://ggplot2.tidyverse.org/reference/aes_.html)
  and the `size` aesthetic for lines, which `ggplot2` deprecated in
  versions 3.0.0 and 3.4.0, and therefore emits no deprecation warnings.
  `GenomicBreaks` now requires `ggplot2` 3.4.0 or later.
- New
  [`oxfordPlotToPlotly()`](https://oist.github.io/GenomicBreaks/reference/oxfordPlotToPlotly.md)
  function, which converts the plots of
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
  to interactive plots of the `plotly` package, in which one can zoom
  and pan, and read the coordinates of an alignment by pointing at it.
  [`plotly::ggplotly()`](https://rdrr.io/pkg/plotly/man/ggplotly.html)
  alone loses the names of the sequences and the lines between them,
  and, in vector graphics, does not draw the alignments shorter than
  about one pixel: the new function restores the names and the lines,
  and draws with WebGL by default. When zooming in shows fewer than two
  sequence names, the axes show positions instead (`chr1 12.5 Mb`),
  computed by the web browser (`coordinates` argument). `plotly` and
  `htmlwidgets` are suggested packages.
- The data of the plots of
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
  has a new `text` column, which gives the coordinates of each alignment
  in the plotted object: the *target* range with its strand, then the
  *query* range. It is mapped to a `text` aesthetic, which static plots
  ignore and interactive plots display.
- New
  [`keepLinked()`](https://oist.github.io/GenomicBreaks/reference/keepLinked.md)
  function, which removes the isolated alignments: those that are not in
  a group of alignments that are near each other on both genomes. In
  Oxford plots, these are the dots away from the diagonals. It is the
  method of the `maf-linked` program of LAST, with the same default
  values, written from the documentation of that program and tested to
  keep the same alignments.
- [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
  gains a `resolution` argument, which simplifies the plot so that it
  looks the same as the complete one in an image of that number of
  pixels: the alignments that are on the same diagonal and less than one
  pixel apart are drawn as a single line. This reduces the number of
  lines, and therefore the size of the files in vector formats (SVG,
  PDF), the memory used by the plot and the weight of interactive plots.
  With it, the new `minPixels` argument removes the lines that remain
  shorter than a number of pixels, such as the dots of the isolated
  alignments.
- In the plots of
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md),
  the name of a reverse-complemented sequence and its `(-)` are now one
  text: in SVG files written by `svglite`, the space between them was
  lost.
- New vignette “Oxford plots for exploration and for presentation”, on
  interactive plots, zooming, the removal of isolated alignments, the
  simplification, and the choice of a graphics device for SVG and PDF
  files. `svglite` is a suggested package.

## GenomicBreaks 0.25.0

- The handling of ranges on the `*` strand (unoriented objects, and
  mapped regions such as the output of
  [`bridgeRegions()`](https://oist.github.io/GenomicBreaks/reference/bridgeRegions.md))
  is experimental: it may change in later versions without being
  considered a breaking change. Inversions are never flagged on such
  ranges, and functions that need orientation, such as
  [`permutationVector()`](https://oist.github.io/GenomicBreaks/reference/permutationVector.md),
  stop with an error.
- New
  [`simulateRearrangements()`](https://oist.github.io/GenomicBreaks/reference/simulateRearrangements.md)
  function, which simulates a pair of genomes rearranged by random
  inversions and transpositions and records the events, and new
  [`permutationVectorToGBreaks()`](https://oist.github.io/GenomicBreaks/reference/permutationVectorToGBreaks.md)
  function, the inverse of
  [`permutationVector()`](https://oist.github.io/GenomicBreaks/reference/permutationVector.md).
  A set of 200 simulations is provided in
  `inst/extdata/simulatedRearrangements.rds` for tests and benchmarks.
- **Breaking change:** `flagTranslocations()` now flags the two places
  where a moved range is seen in the order of the *target* genome: its
  payload region (`tra` flag, as before) and its site, the pair of
  adjacent ranges between which it is found on the *query* genome (new
  `trs` flag, on the first range of the pair). The `both` argument and
  the `tra` flag on the *query* ranges are removed: they computed the
  site by swapping the genomes and sorting again, which put the flag on
  the second range of the site when it was on the minus strand, and on
  the wrong row when *target* ranges were duplicated. `flagAll()` still
  uses only the `tra` flag.
- The `tol` argument of `flagTranslocations()` is now implemented, with
  the same meaning as in `flagInversions()`.
- [`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md)
  now coalesces over *mapped regions*: in an object that mixes oriented
  ranges and ranges on the `*` strand, such as the output of
  [`bridgeRegions()`](https://oist.github.io/GenomicBreaks/reference/bridgeRegions.md)
  added to the alignments, the oriented ranges are coalesced and absorb
  the unstranded ranges that they contain on both genomes
  (experimental). Before, such objects were not coalesced at all, and
  mapped regions of width zero on one genome caused an error.
- `flagInversions()` no longer flags triplets that contain a range on
  the `*` strand, such as a colinear `+ * +` triplet made by adding the
  output of
  [`bridgeRegions()`](https://oist.github.io/GenomicBreaks/reference/bridgeRegions.md)
  to an object: inversions can not be determined without orientation.
  `flagDoubleInversions()` and `flagTwinInversions()` already required
  known strands; this is now documented.
- `flagTranslocations()` now tests unstranded ranges in both directions,
  instead of as plus-strand ranges, so that its result on unoriented
  objects no longer depends on the orientation of the *query* sequences.
  As orientation is unknown, more ranges can be flagged as moved (see
  the help page). `flagAll()` gives precedence to colinearity on such
  ranges, instead of failing (experimental).
- [`flagPairs()`](https://oist.github.io/GenomicBreaks/reference/flagPairs.md)
  no longer flags all pairs that involve a range on the `*` strand as
  boundaries (`Bnd`): they are now `Col` when adjacent in an order
  compatible with colinearity, `Scr` when not adjacent, and `NA` when
  adjacent but undetermined (experimental). The factor levels are
  unchanged.
- Ranges of width zero on one or both genomes, such as the mapped
  regions that
  [`bridgeRegions()`](https://oist.github.io/GenomicBreaks/reference/bridgeRegions.md)
  returns between adjacent alignments, broke the adjacency tests of
  `flagColinearAlignments()`,
  [`flagPairs()`](https://oist.github.io/GenomicBreaks/reference/flagPairs.md)
  and the functions that flag structural variants:
  [`GenomicRanges::precede()`](https://rdrr.io/pkg/IRanges/man/nearest-methods.html)
  and [`follow()`](https://rdrr.io/pkg/IRanges/man/nearest-methods.html)
  report a zero-width range as adjacent to itself. The adjacency tests
  now place such ranges between the bases that surround them. Results on
  objects without zero-width ranges are unchanged.
- [`permutationVector()`](https://oist.github.io/GenomicBreaks/reference/permutationVector.md),
  and therefore
  [`inversionDistance()`](https://oist.github.io/GenomicBreaks/reference/inversionDistance.md)
  and
  [`breakpointGraphProperties()`](https://oist.github.io/GenomicBreaks/reference/breakpointGraphProperties.md),
  now stop with an error when a range is on the `*` strand, instead of
  counting it as a plus-strand range.
- `showTranslocations()`, `filterTranslocations()` and
  `removeTranslocations()` now use both the `tra` and `trs` flags, so
  that moves seen only at their site are no longer ignored. A moved
  range seen at both places is counted once.
- **Breaking change:**
  [`dist2next()`](https://oist.github.io/GenomicBreaks/reference/dist2next.md)
  now returns the number of bases between two ranges, as
  [`GenomicRanges::distance()`](https://rdrr.io/pkg/IRanges/man/nearest-methods.html)
  does (`0` for adjacent or overlapping ranges), instead of that number
  plus one. The `tol` argument of
  [`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md),
  `flagColinearAlignments()` and `flagInversions()` now bridges gaps of
  up to `tol` bases, as documented, instead of gaps shorter than `tol`.
  With a finite `tol`, results change where a gap is exactly `tol` bases
  wide; for example `coalesce_contigs(gb, tol = 0)` now merges adjacent
  colinear ranges. Results with the default `tol = Inf` are unchanged.
- `flagDoubleInversions()` now requires the ranges before and after the
  triplet to be colinear with it: on the plus strand for the `bcA` and
  `Cab` patterns, and on the minus strand for `BAc` and `aCB`.
  Previously, it also flagged triplets that require three inversions,
  and triplets whose neighbours map elsewhere in the *query* genome. The
  flag is now set on the left flank, as in `flagInversions()` and
  `flagTwinInversions()`. As a consequence, `filterDoubleInversions()`
  now returns the central triplet (it returned its last two ranges and
  the right flank), and `removeDoubleInversions()` was adjusted to
  remove the same three ranges.
- `flagDoubleInversions()` and `flagTwinInversions()` now require all
  the ranges of a pattern to be on the same *target* sequence, like
  `flagInversions()` does.
- `flagInversions()` and
  [`flagPairs()`](https://oist.github.io/GenomicBreaks/reference/flagPairs.md)
  ignored the first range of the object when testing whether two ranges
  are adjacent on the *query* genome. For example,
  `flagPairs(exampleInversionGarg2019)` now returns `Scr` instead of
  `Inv` for ranges 4 and 5, which are separated by range 1 on the
  *query*.
- `filterTranslocations(remove = TRUE)` returned an empty object when no
  translocation was flagged; it now returns all the ranges.
- `leftInversionGaps()` now returns one gap per inversion, as a
  zero-width range when the left flank and the central range are
  adjacent or overlap (these inversions were dropped), with a new
  `flagIndex` metadata column giving the position of the left flank. A
  new `detect` argument allows to reuse existing `inv` flags, for
  instance computed with a `tol` value.

## GenomicBreaks 0.24.0

- Support correction for unaligned bases in
  [`JC69_distance()`](https://oist.github.io/GenomicBreaks/reference/JC69_distance.md).
- Refactor breakpoint graph code.
- Add new example `GBreaks` objects from the litterature.

## GenomicBreaks 0.23.0

- Support for the *blasttab+* format in
  [`load_genomic_breaks()`](https://oist.github.io/GenomicBreaks/reference/load_genomic_breaks.md).

## GenomicBreaks 0.22.0

- New
  [`K80_gap_distance()`](https://oist.github.io/GenomicBreaks/reference/K80_gap_distance.md)
  function for Nishimaki and Sato’s K2P + Gap distance.

## GenomicBreaks 0.21.0

- New `flagTwinInversions()` function with example data.
- Support all-zero substitution matrices in the distance functions
  introduced earlier.

## GenomicBreaks 0.20.0

- Correct GC content calculation in
  [`T92_distance()`](https://oist.github.io/GenomicBreaks/reference/T92_distance.md)
  and add two alternatives.
- Add three more distances suggested by Copilot. The code is not
  proofread yet; take the results with skepticism.
  [`TN93_distance()`](https://oist.github.io/GenomicBreaks/reference/TN93_distance.md),
  [`HKY85_distance()`](https://oist.github.io/GenomicBreaks/reference/HKY85_distance.md),
  [`logDet_distance()`](https://oist.github.io/GenomicBreaks/reference/logDet_distance.md).

## GenomicBreaks 0.19.0

- Add a
  [`GCequilibrium()`](https://oist.github.io/GenomicBreaks/reference/GCequilibrium.md),
  [`GCpressure()`](https://oist.github.io/GenomicBreaks/reference/GCpressure.md)
  and
  [`GCproportion()`](https://oist.github.io/GenomicBreaks/reference/GCproportion.md)
  function.
- Add a
  [`P_error()`](https://oist.github.io/GenomicBreaks/reference/P_distance.md)
  function to compute the binomial standard error on
  [`P_distance()`](https://oist.github.io/GenomicBreaks/reference/P_distance.md)
- Add lazy-loaded example data, `exampleProbabilityMatrix` and
  `exampleSubstitutionMatrix` for easy testing of the functions above.

## GenomicBreaks 0.18.0

- New
  [`tau_index()`](https://oist.github.io/GenomicBreaks/reference/tau_index.md)
  function. Closes
  [\#16](https://github.com/oist/GenomicBreaks/issues/16)
- Reform the nucleotide distance functions to also take count matrices
  as input.
- Implement the 4 variants of percent nucleotide difference in
  [`P_distance()`](https://oist.github.io/GenomicBreaks/reference/P_distance.md)
  as defined by [May (2004)](https://doi.org/10.1016/j.str.2004.04.001).
  Closes [\#26](https://github.com/oist/GenomicBreaks/issues/26)
- Add a
  [`gapProportion()`](https://oist.github.io/GenomicBreaks/reference/gapProportion.md)
  function.

## GenomicBreaks 0.17.0

- Switch to semantic versioning.
- New
  [`P_distance()`](https://oist.github.io/GenomicBreaks/reference/P_distance.md)
  (ungapped percent difference) distance function.

## GenomicBreaks 0.16.3

- New
  [`F81_distance()`](https://oist.github.io/GenomicBreaks/reference/F81_distance.md)
  (Felsenstein 1981) distance function.
- Documentation and namespace fixes.

## GenomicBreaks 0.16.2

- New
  [`matchPairs()`](https://oist.github.io/GenomicBreaks/reference/matchPairs.md)
  function to remove non-syntenic regions.

## GenomicBreaks 0.16.1

- Fix a bug where `removeInversions()`, `removeDoubleInversions()`, and
  `removeTranslocations()` would discard all the ranges if no inversion,
  double inversion or translocation (respectively) were found.

## GenomicBreaks 0.16.0

- New functions to consolidate alignments by removing structural
  variants and re-coalescing the objects: `removeInversions()`,
  `removeDoubleInversions()`, and `removeTranslocations()`.

## GenomicBreaks 0.15.0

- New `detect` option in the show and filter functions for inversions
  and translocations, to re-compute flags automatically and simplify
  interactive use. Set to `FALSE` and flag manually when performance is
  an issue.

## GenomicBreaks 0.14.10

- New
  [`slidingWindow()`](https://oist.github.io/GenomicBreaks/reference/slidingWindow.md)
  function to compute similarity indices on windowed intervals.
- Experimental `tile` argument in
  [`strand_randomisation_index()`](https://oist.github.io/GenomicBreaks/reference/strand_randomisation_index.md).
  It will be removed once
  [`slidingWindow()`](https://oist.github.io/GenomicBreaks/reference/slidingWindow.md)
  can be applied to `strand_randomisation_index`.

## GenomicBreaks 0.14.9

- New distance functions written by Zikun Yang.

## GenomicBreaks 0.14.8

- Update for Bioc 3.21 and R 4.5.
- New experimental inversion analysis functions written by Bruna
  Fistarol.
- Namespace and documentation fixes.
- Guard against empty `GBreaks` objects in
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md).

### Dropped features

- Removed `bp_coverage`, not used anymore.
- Removed support for Axt files as CNEr is broken for the moment.

## GenomicBreaks 0.14.7

- Correct a bug in
  [`load_genomic_breaks()`](https://oist.github.io/GenomicBreaks/reference/load_genomic_breaks.md)
  where sequence lengths would be too long of 1 nucleotide when loaded
  from MAF files.

## GenomicBreaks 0.14.6

- Experimental support for loading sequence information from FASTA
  files.

## GenomicBreaks 0.14.5

- Support loading MAF files where alignment sign is on the query.
- Correct example data to make it really one-to-one.

## GenomicBreaks 0.14.4

- Remove dependency on BOOST thanks to C++ code taken from LAST (M.
  Frith / GPLv3+).

## GenomicBreaks 0.14.3

### New functionalities

- New
  [`scaffoldByFlipAndMerge()`](https://oist.github.io/GenomicBreaks/reference/scaffoldByFlipAndMerge.md)
  and
  [`splitSeqLevel()`](https://oist.github.io/GenomicBreaks/reference/splitSeqLevel.md)
  functions for trivial scaffolding by hand.

## GenomicBreaks 0.14.2

### New functionalities

- New
  [`GBreaksToMatrix()`](https://oist.github.io/GenomicBreaks/reference/GBreaksToMatrix.md)
  function to apply image processing approaches on scrambling patterns.
- New
  [`keepLongestPair()`](https://oist.github.io/GenomicBreaks/reference/keepLongestPair.md)
  function to focus on the longest sequence feature in each genome.
- New
  [`wholeGenomeClassification()`](https://oist.github.io/GenomicBreaks/reference/wholeGenomeClassification.md)
  function to classify *isolated alignments*, *collinear alignments*,
  *bridge regions* and *breakpoint regions*.

## GenomicBreaks 0.14.1

### Bug fixes

- Correct a 1-nt shift in minus-strand coordinates of the *query* genome
  of *GBreaks* objects loaded from MAF files. This shift could cause
  overlapping ranges that crashed the coalescing algorithm.
- [`bridgeRegions()`](https://oist.github.io/GenomicBreaks/reference/bridgeRegions.md)
  now returns empty *GBreaks* objects if no bridge region was found.
  Closes issue [\#20](https://github.com/oist/GenomicBreaks/issues/20).
- Allow
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
  to work on genomes larger than the maximum 32-bit integer. Closes
  issue [\#24](https://github.com/oist/GenomicBreaks/issues/24).

### New functionalities

- New `flipInversions()` function to remove detected inversions before
  searching for nested ones.
- New `filterDoubleInversions()` function for extracting double
  inversions.

## GenomicBreaks 0.14.0

- The
  [`load_genomic_breaks()`](https://oist.github.io/GenomicBreaks/reference/load_genomic_breaks.md)
  function gains support for files in the *Multiple Alignment Format*
  (MAF).

## GenomicBreaks 0.13.1

### New functionalities

- The
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
  function gains a `col` argument for choosing to color by strand or by
  score.

### Bug fixes

- In
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md),
  the sequence names are now centered on their region.

## GenomicBreaks 0.13.0

### Important bug fixes

- The `flagColinearAlignments()` and
  [`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md)
  functions were corrected so that strandless ranges are called
  *colinear* when they satisfy the conditions on any strand. Before,
  they would be treated like plus-strand ranges, causing failure to
  detect colinearity on the minus strand.

### New functionalities

- New
  [`getSeq()`](https://oist.github.io/GenomicBreaks/reference/getSeq.md)
  method for `GRanges` and `GBreaks` objects that have proper `seqinfo`
  for an installed `BSgenome` package.
- New
  [`pairwiseAlignment()`](https://oist.github.io/GenomicBreaks/reference/pairwiseAlignment.md)
  method for `GRanges` and `GBreaks` objects, that will call
  [`getSeq()`](https://oist.github.io/GenomicBreaks/reference/getSeq.md)
  automatically.
- New “mid” option to the `direction` argument of
  [`get_bps()`](https://oist.github.io/GenomicBreaks/reference/get_bps.md),
  to output breakpoints at mid-distance between ranges.
- New
  [`bridgeRegions()`](https://oist.github.io/GenomicBreaks/reference/bridgeRegions.md)
  function that maps unaligned regions of the *target* to the *query*
  genome when they are flanked by colinear regions.
- `filterTranslocations()` gains a `remove` flag and
  `flagTranslocations` gains a `both` flag.
- `swap` gains a `sort` flag, so that in interactive sessions,
  `gb |> swap() |> sort(i=T)` can be replaced by the shorter
  `gb |> swap(s = T)`.

### Backwards-incompatible changes

- The function `bp_heatmap` now expects to genome sequences to be
  reachable via
  [`BSgenome::getBSgenome`](https://rdrr.io/pkg/BSgenome/man/available.genomes.html).
- The function `dist2next` now operates on `GRanges` and `GBreaks`, and
  its main argument is renamed to `x`.

## GenomicBreaks 0.12.2

### New functionalities

- The function `forceSeqLevels()` now operates on both the *target* and
  the *query* ranges of `GBreaks` objects.
- New example data set: *Neurospora crassa* chromosome III aligned to
  its homologue in *Podospora comata*: chromosome 7.
- New
  [`strand_randomisation_index()`](https://oist.github.io/GenomicBreaks/reference/strand_randomisation_index.md).
- [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
  includes strand information in the returned object.
- New `type = 'none'` option for
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md),
  for better customisation.

## GenomicBreaks 0.12.1

- The
  [`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md)
  function now plots the name of the selected sequence levels instead of
  `target` and `query`. The labels can be overriden with the
  `dna_seg_labels` parameters. Closes issue
  [\#6](https://github.com/oist/GenomicBreaks/issues/6).

## GenomicBreaks 0.12.0

### Backwards-incompatible changes

- Removed `selChroms` parameter in
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md).
- New defaults for
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md):
  fixed-ratio line plot with round ends and size of 1. Axis labels are
  now “target” and “query” by default. In any case, Seqname is displayed
  instead of genome name if there is only one sequence in the ranges
  object.

### New functionalities

- New function
  [`orderQuerySeqLevels()`](https://oist.github.io/GenomicBreaks/reference/orderQuerySeqLevels.md)
  to better diagonalise dot plots.
- New `diag` parameter in
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
  to diagonalise the plots by re-ordering *query* sequence levels.
- New `size` parameter in
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
- New
  [`guessSeqLengths()`](https://oist.github.io/GenomicBreaks/reference/guessSeqLengths.md)
  and
  [`forceSeqLengths()`](https://oist.github.io/GenomicBreaks/reference/forceSeqLengths.md)
  functions to use as last ressort when sequence lengths are not known.

## GenomicBreaks 0.11.0

### Backwards-incompatible changes

- Remove project-specific `load_one_to_ones` function.

## GenomicBreaks 0.10.0

### Backwards-incompatible changes

- Removed `flagInsersions`, redundant with `flagTranslocations()` and
  buggy on minus strands.
- [`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md)
  now plots coordinates and a scale bar by default.

### New functionalities

- New
  [`flagPairs()`](https://oist.github.io/GenomicBreaks/reference/flagPairs.md)
  function to exhaustively flag windows of 2 successive `GBreaks`
  entries.
- New
  [`gb2xlim()`](https://oist.github.io/GenomicBreaks/reference/gb2xlim.md)
  function to narrow focus on plots made with
  [`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md).
- New
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
  function to create macrosynteny plots. Thanks to Aleksandra Bliznina.
- In
  [`mergeSeqLevels()`](https://oist.github.io/GenomicBreaks/reference/mergeSeqLevels.md),
  use maximal end value for each `seqlevel` if no if no `seqlengths`
  were provided.
- A new set of example 5-uplets, to illustrate double inversions.
- Flag double inversions with `flagDoubleInversions()` and `flagAll()`,
  test them with `exampleDoubleInversion`.

### Bug fixes

- Add strand check on `flagTranslocations()` so that it does not return
  a false positive on `exampleDoubleInversion`.

## GenomicBreaks 0.9.1

### New functionalities

- `flagAll()` now ensures that flags do not collide, and reports
  translocations.

## GenomicBreaks 0.9.0

### New functionalities

- New functions `flagTranslocations()`, `showTranslocations()` a
  `filterTranslocations()`.
- New `filterColinearRegions()` function.
- New
  [`cleanGaps()`](https://oist.github.io/GenomicBreaks/reference/cleanGaps.md)
  function that is guaranteed to return only the intervals between the
  input ranges.
- The
  [`GBreaks()`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
  constructor now accepts three new parameters, `target`, `query` and
  `strand`, to construct `GBreaks` objects directly from `GRanges`
  objects.
- New [`range()`](https://rdrr.io/r/base/range.html) methods for
  `GBreaks` objects, that runs `GRanges::range` on each pair of
  target/query *seqnames*, ignoring strand information.
- New
  [`subsetByOverlaps()`](https://rdrr.io/pkg/IRanges/man/findOverlaps-methods.html)
  range that combines regions overlapping by their *target* or by their
  *query* ranges.

### Bug fixes

- `flagColinearAlignments()` now handles properly strandless ranges.
  (Issue [\#1](https://github.com/oist/GenomicBreaks/issues/1))
- [`swap()`](https://oist.github.io/GenomicBreaks/reference/swap.md) now
  returns proper
  [`GBreaks()`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
  objects.

## GenomicBreaks 0.8.0

### Backwards-incompatible changes

- Remove `flagInterruptions`, which was nonsense.

### New functionalities

- New
  [`isSorted()`](https://oist.github.io/GenomicBreaks/reference/isSorted.md)
  method to properly test with `ignore.strand` set to `TRUE`.
- Default
  [`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md)
  to the first *sequence level* of the `GBreaks` object.
- [`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md)
  now renders regions as blocks and not arrows as the strand information
  is encoded in the color and shape of the comparison bands. It also
  plots in light blue the blocks that are not matched. Closes issues
  [\#3](https://github.com/oist/GenomicBreaks/issues/3) and
  [\#5](https://github.com/oist/GenomicBreaks/issues/5).
- Added example data, see ?StructuralVariants and \`vignette(“Structural
  Variants”, package = “GenomicBreaks”) for details.

### Bug fixes

- In `flagInversions()`, check if input was sorted. Closes Issue
  [\#2](https://github.com/oist/GenomicBreaks/issues/2).
- `flagLongShort()` now handles the case where some annotations do not
  match.

## GenomicBreaks 0.7.1

- Fix namespace and variable bugs that were preventing
  [`reverse()`](https://oist.github.io/GenomicBreaks/reference/reverse.md)
  to run.

## GenomicBreaks 0.7.0

- New
  [`mergeSeqLevels()`](https://oist.github.io/GenomicBreaks/reference/mergeSeqLevels.md)
  function to concatenate sequence features, for instance before
  plotting.
- New
  [`reverse()`](https://oist.github.io/GenomicBreaks/reference/reverse.md)
  method for `GBreaks` and `GRanges` objects.
- Really return a `GBreaks` object in
  [`coalesce_contigs()`](https://oist.github.io/GenomicBreaks/reference/coalesce_contigs.md).
- Pass extra arguments from
  [`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md)
  to
  [`genoPlotR::plot_gene_map`](https://rdrr.io/pkg/genoPlotR/man/plot_gene_map.html).

## GenomicBreaks 0.6.0

- Add pairwise chromosome plot functions using the
  [`genoPlotR`](http://genoplotr.r-forge.r-project.org) package, see in
  particular
  [`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md).

## GenomicBreaks 0.5.3

- *pkgdown* update.

## GenomicBreaks 0.5.2

- Greatly speed up `flagLongShort()`.

## GenomicBreaks 0.5.1

- Correct a variable name bug in `flagLongShort()`.
- Export the
  [`GBreaks()`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
  constructor.

## GenomicBreaks 0.5.0

- Add a `flagLongShort()` function to transfer annotations about
  chromosome arms.

## GenomicBreaks 0.4.0

- Use alignments of *Saccharomyces paradoxus* to *S. cerevisiae* as
  example data.
- Addition of a
  [`GOC()`](https://oist.github.io/GenomicBreaks/reference/GOC.md)
  function to calculate Gene Order Conservation.

## GenomicBreaks 0.3.0

- Added the `leftInversionGaps()` function.

## GenomicBreaks 0.2.0

- Document the package with [`pkgdown`](https://pkgdown.r-lib.org/).
