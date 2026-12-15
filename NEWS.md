# GenomicBreaks 1.1.0

 * `makeOxfordPlots()` uses `theme_bw()`, and `col` accepts any metadata
   column of the object (experimental).
 * New experimental functions, which may change in a minor release (see
   _Versioning_ in the README): `highlightRegions()`, which draws rectangles over or under an Oxford plot,
   for instance around the inversions found by `iterateSVs()`, dropping or
   enlarging the ones too small to be seen; and `svTypeOfAlignments()`,
   which gives the type of the structural variant that contains each
   alignment, to colour the translocated alignments.  New `addAdjacencies()`,
   which links with arrows the ends of alignments that are neighbours on a
   genome; the vignette _Finding structural variants_ uses it with the
   breakpoint dots of `highlightRegions(shape = "none")`.  New
   `makeParallelPlot()`, a parallel plot drawn with `ggplot2`, which shows the
   inversions as arcs between their breakpoints.
 * The vignette _Oxford plots for exploration and for presentation_ explains
   how to save an interactive plot with `htmlwidgets::saveWidget()`, and its
   table of contents on the website lists all the subsections.

# GenomicBreaks 1.0.0

## New functions

 * New `findSVs()` and `iterateSVs()` functions (experimental), which find
   structural variants by matching patterns and reports them as a `GBreaks`
   object.
 * New `zoomOn()` function, which subsets a `GBreaks` object to a region of
   both genomes, and leaves some flanking information for easier plotting.
 * New `breakpointsInInversions()` function (experimental), which counts, for
   each structural variant, its breakpoint regions that fall in another
   inversion.
 * New `structuralVariantPatterns()` function, which lists the patterns used by
  `findSVs()
 * New _monkey indices_: `wukong_index()`, `abu_index()`, `albert_index()`,
   `marcel_index()`, `imo_index()`, `rafiki_index()`, `hanuman_index()`,
   `jack_index()`, `able_index()`, `mizaru_index()`, `george_index()` and
   `baker_index()`.  They are twelve summary statistics that were not designed
   to represent a biological fact: they were retained from a screen of 5,420
   mechanically assembled functions because their values are reproducible,
   structured by phylogeny, different from those of shuffled alignments, and
   not strongly correlated with the existing statistics nor with each other.
   See `?monkey_indices`.
 * New `orientQuerySeqLevels()` function, which tells which _query_ sequences
   to reverse-complement so that their alignments follow the diagonal of a
   pairwise plot.  It uses the covariance of the coordinates of the aligned
   bases, so that, unlike the orientation of the majority of the aligned bases
   (as in `last-dotplot --strands2=1`), it follows the flanks of inversions
   that are longer than them.
 * New `oxfordPlotToPlotly()` function, which converts the plots of
   `makeOxfordPlots()` to interactive plots of the `plotly` package.
 * New `keepLinked()` function, which removes the isolated alignments like the
   `maf-linked` program of LAST.
 * New `simulateRearrangements()` function, which simulates a pair of genomes
   rearranged by random inversions and transpositions and records the events.
   A set of 200 simulations is provided in
   `inst/extdata/simulatedRearrangements.rds` for tests and benchmarks.

## New vignettes
   
 * New vignette _Monkey indices_ (`vignette("MonkeyIndices")`), which defines
   the monkey indices and reports how they were selected and how they behave
   on the alignments of the screen.  The code of the screen is in
   `inst/scripts/monkey_screen/`.
 * New vignette "Oxford plots for exploration and for presentation", on
   interactive plots, zooming, the removal of isolated alignments, the
   simplification, and the choice of a graphics device for SVG and PDF files.
   `svglite` is a suggested package.

## Breaking changes

 * The functions that flagged structural variants, and
   those that showed, filtered or removed the flagged ranges, are removed:
   `flagInversions`, `flagDoubleInversions`, `flagTwinInversions`,
   `flagTranslocations`, `flagAll`, `showInversions`, `showTranslocations`,
   `filterInversions`, `filterDoubleInversions`, `filterTranslocations`,
   `removeInversions`, `removeDoubleInversions`, `removeTranslocations`,
   `flipInversions`, `leftInversionGaps`, `flagColinearAlignments`,
   `filterColinearRegions` and `flagLongShort` are removed.
 * The R Markdown templates _Count Features_ and _Aggregate Results_ are removed.
 * `slidingWindow()` now returns a `GRangesList`, as it already did with
    `cut = FALSE`, instead of a list of `GBreaks` objects.
 * `makeOxfordPlots()` colours the alignments by strand by default.

## Other
   
 * `permutationVectorToGBreaks()` accepts named vectors.
 * `load_genomic_breaks()` warns when a GFF3 file has no row of the requested
   `type`, and names the types that the file has, instead of returning an
   empty object without a message.  Some files have their alignment blocks
   in `match` rows only, which the default `type = "match_part"` does not
   read.
 * `GenomicBreaks` now imports `Seqinfo` instead of `GenomeInfoDb`, and
   therefore requires Bioconductor 3.22 or later.  The example objects need
   the `Seqinfo` package, where the `Seqinfo` class moved in Bioconductor
   3.22, but installation on earlier releases did not stop for lack of it
   (#70).  The functions that `GenomicBreaks` took from `GenomeInfoDb` are
   all defined in `Seqinfo`, which `GenomeInfoDb` re-exports only
   temporarily.
 * `slidingWindow()` cuts the alignments of all windows in one call instead of
   one call per window (13 s to 0.2 s on the yeast example alignment).
 * `diag` in `makeOxfordPlots()` can also be a `GBreaks` object, such as the
   one from which the plotted object was extracted with `zoomOn()`: the
   _query_ sequences that are reverse-complemented in its plot are then
   reverse-complemented in the new plot too, so that the two can be compared.
 * `makeOxfordPlots()` no longer uses `aes_string()` and the `size` aesthetic
   for lines, which `ggplot2` deprecated in versions 3.0.0 and 3.4.0, and
   therefore emits no deprecation warnings.  `GenomicBreaks` now requires
   `ggplot2` 3.4.0 or later.
 * `makeOxfordPlots()` gains a `resolution` argument, which simplifies the
   plot so that it looks the same as the complete one in an image of that
   number of pixels, but takes less memory or disk space.
 * In the plots of `makeOxfordPlots()`, the name of a reverse-complemented
   sequence and its `(-)` are now one text: in SVG files written by `svglite`,
   the space between them was lost.

# GenomicBreaks 0.24.0

 * Support correction for unaligned bases in `JC69_distance()`.
 * Refactor breakpoint graph code.
 * Add new example `GBreaks` objects from the litterature.

# GenomicBreaks 0.23.0

 * Support for the _blasttab+_ format in `load_genomic_breaks()`.

# GenomicBreaks 0.22.0

 * New `K80_gap_distance()` function for Nishimaki and Sato's K2P + Gap distance.

# GenomicBreaks 0.21.0

 * New `flagTwinInversions()` function with example data.
 * Support all-zero substitution matrices in the distance functions introduced
   earlier.

# GenomicBreaks 0.20.0

 * Correct GC content calculation in `T92_distance()` and add two alternatives.
 * Add three more distances suggested by Copilot.  The code is not proofread
   yet; take the results with skepticism.  `TN93_distance()`, `HKY85_distance()`,
   `logDet_distance()`.

# GenomicBreaks 0.19.0

 * Add a `GCequilibrium()`, `GCpressure()` and `GCproportion()` function.
 * Add a `P_error()` function to compute the binomial standard error on
   `P_distance()`
 * Add lazy-loaded example data, `exampleProbabilityMatrix` and
   `exampleSubstitutionMatrix` for easy testing of the functions above.

# GenomicBreaks 0.18.0

 * New `tau_index()` function. Closes #16
 * Reform the nucleotide distance functions to also take count matrices as input.
 * Implement the 4 variants of percent nucleotide difference in `P_distance()`
   as defined by [May (2004)](https://doi.org/10.1016/j.str.2004.04.001).
   Closes #26
 * Add a `gapProportion()` function.

# GenomicBreaks 0.17.0

 * Switch to semantic versioning.
 * New `P_distance()` (ungapped percent difference) distance function.

# GenomicBreaks 0.16.3

 * New `F81_distance()` (Felsenstein 1981) distance function.
 * Documentation and namespace fixes.

# GenomicBreaks 0.16.2

 * New `matchPairs()` function to remove non-syntenic regions.

# GenomicBreaks 0.16.1

 * Fix a bug where `removeInversions()`, `removeDoubleInversions()`,
   and `removeTranslocations()` would discard all the ranges if no inversion,
   double inversion or translocation (respectively) were found.

# GenomicBreaks 0.16.0

 * New functions to consolidate alignments by removing structural variants and
   re-coalescing the objects: `removeInversions()`, `removeDoubleInversions()`,
   and `removeTranslocations()`.

# GenomicBreaks 0.15.0

 * New `detect` option in the show and filter functions for inversions and
   translocations, to re-compute flags automatically and simplify interactive
   use.  Set to `FALSE` and flag manually when performance is an issue.

# GenomicBreaks 0.14.10

 * New `slidingWindow()` function to compute similarity indices on windowed 
   intervals.
 * Experimental `tile` argument in `strand_randomisation_index()`.  It will be
   removed once `slidingWindow()` can be applied to `strand_randomisation_index`.

# GenomicBreaks 0.14.9

 * New distance functions written by Zikun Yang.

# GenomicBreaks 0.14.8

 * Update for Bioc 3.21 and R 4.5.
 * New experimental inversion analysis functions written by Bruna Fistarol.
 * Namespace and documentation fixes.
 * Guard against empty `GBreaks` objects in `makeOxfordPlots()`.
 
## Dropped features

 * Removed `bp_coverage`, not used anymore.
 * Removed support for Axt files as CNEr is broken for the moment.

# GenomicBreaks 0.14.7

 * Correct a bug in `load_genomic_breaks()` where sequence lengths would be
   too long of 1 nucleotide when loaded from MAF files.

# GenomicBreaks 0.14.6

 * Experimental support for loading sequence information from FASTA files.

# GenomicBreaks 0.14.5

 * Support loading MAF files where alignment sign is on the query.
 * Correct example data to make it really one-to-one.

# GenomicBreaks 0.14.4

 * Remove dependency on BOOST thanks to C++ code taken from LAST
   (M. Frith / GPLv3+).

# GenomicBreaks 0.14.3

## New functionalities

 * New `scaffoldByFlipAndMerge()` and `splitSeqLevel()` functions for trivial
   scaffolding by hand.

# GenomicBreaks 0.14.2

## New functionalities

 * New `GBreaksToMatrix()` function to apply image processing approaches on
   scrambling patterns.
 * New `keepLongestPair()` function to focus on the longest sequence feature
   in each genome.
 * New `wholeGenomeClassification()` function to classify _isolated alignments_,
   _collinear alignments_, _bridge regions_ and _breakpoint regions_.

# GenomicBreaks 0.14.1

## Bug fixes

 * Correct a 1-nt shift in minus-strand coordinates of the _query_ genome of
   _GBreaks_ objects loaded from MAF files.  This shift could cause overlapping
   ranges that crashed the coalescing algorithm.
 * `bridgeRegions()` now returns empty _GBreaks_ objects if no bridge region
   was found.  Closes issue #20.
 * Allow `makeOxfordPlots()` to work on genomes larger than the maximum
   32-bit integer.  Closes issue #24.

## New functionalities

 * New `flipInversions()` function to remove detected inversions before
   searching for nested ones.
 * New `filterDoubleInversions()` function for extracting double inversions.

# GenomicBreaks 0.14.0

 * The `load_genomic_breaks()` function gains support for files in the
   _Multiple Alignment Format_ (MAF).

# GenomicBreaks 0.13.1

## New functionalities

 * The `makeOxfordPlots()` function gains a `col` argument for choosing to color
   by strand or by score.
   
## Bug fixes

 * In `makeOxfordPlots()`, the sequence names are now centered on their region.

# GenomicBreaks 0.13.0

## Important bug fixes

 * The `flagColinearAlignments()` and `coalesce_contigs()` functions were
   corrected so that strandless ranges are called _colinear_ when they satisfy
   the conditions on any strand.  Before, they would be treated like plus-strand
   ranges, causing failure to detect colinearity on the minus strand.

## New functionalities

 * New `getSeq()` method for `GRanges` and `GBreaks` objects that have proper
   `seqinfo` for an installed `BSgenome` package.
 * New `pairwiseAlignment()` method for `GRanges` and `GBreaks` objects, that
   will call `getSeq()` automatically.
 * New "mid" option to the `direction` argument of `get_bps()`, to output
   breakpoints at mid-distance between ranges.
 * New `bridgeRegions()` function that maps unaligned regions of the _target_ to
   the _query_ genome when they are flanked by colinear regions.
 * `filterTranslocations()` gains a `remove` flag and `flagTranslocations`
   gains a `both` flag.
 * `swap` gains a `sort` flag, so that in interactive sessions,
   `gb |> swap() |> sort(i=T)` can be replaced by the shorter `gb |> swap(s = T)`.

## Backwards-incompatible changes

 * The function `bp_heatmap` now expects to genome sequences to be reachable
   via `BSgenome::getBSgenome`.
 * The function `dist2next` now operates on `GRanges` and `GBreaks`, and its
   main argument is renamed to `x`.

# GenomicBreaks 0.12.2

## New functionalities

 * The function `forceSeqLevels()` now operates on both the _target_ and
   the _query_ ranges of `GBreaks` objects.
 * New example data set:  _Neurospora crassa_ chromosome III aligned to its
   homologue in _Podospora comata_: chromosome 7.
 * New `strand_randomisation_index()`.
 * `makeOxfordPlots()` includes strand information in the returned object.
 * New `type = 'none'` option for `makeOxfordPlots()`, for better customisation.

# GenomicBreaks 0.12.1

 * The `plotApairOfChrs()` function now plots the name of the selected sequence
   levels instead of `target` and `query`.  The labels can be overriden with
   the `dna_seg_labels` parameters.  Closes issue #6.

# GenomicBreaks 0.12.0

## Backwards-incompatible changes

 * Removed `selChroms` parameter in `makeOxfordPlots()`.
 * New defaults for `makeOxfordPlots()`: fixed-ratio line plot with round ends and
   size of 1.  Axis labels are now "target" and "query" by default.  In any
   case, Seqname is displayed instead of genome name if there is only one
   sequence in the ranges object.

## New functionalities

 * New function `orderQuerySeqLevels()` to better diagonalise dot plots.
 * New `diag` parameter in `makeOxfordPlots()` to diagonalise the plots by
   re-ordering _query_ sequence levels.
 * New `size` parameter in `makeOxfordPlots()`
 * New `guessSeqLengths()` and `forceSeqLengths()` functions to use as last
   ressort when sequence lengths are not known.

# GenomicBreaks 0.11.0

## Backwards-incompatible changes

* Remove project-specific `load_one_to_ones` function.

# GenomicBreaks 0.10.0

## Backwards-incompatible changes

* Removed `flagInsersions`, redundant with `flagTranslocations()` and buggy
  on minus strands.
* `plotApairOfChrs()` now plots coordinates and a scale bar by default.

## New functionalities

* New `flagPairs()` function to exhaustively flag windows of 2 successive
  `GBreaks` entries.
* New `gb2xlim()` function to narrow focus on plots made with `plotApairOfChrs()`.
* New `makeOxfordPlots()` function to create macrosynteny plots.  Thanks to
  Aleksandra Bliznina.
* In `mergeSeqLevels()`, use maximal end value for each `seqlevel` if no
  if no `seqlengths` were provided.
* A new set of example 5-uplets, to illustrate double inversions.
* Flag double inversions with `flagDoubleInversions()` and `flagAll()`, test
  them with `exampleDoubleInversion`.

## Bug fixes

* Add strand check on `flagTranslocations()` so that it does not return a
  false positive on `exampleDoubleInversion`.

# GenomicBreaks 0.9.1

## New functionalities

* `flagAll()` now ensures that flags do not collide, and reports translocations.

# GenomicBreaks 0.9.0

## New functionalities

* New functions `flagTranslocations()`, `showTranslocations()` a
  `filterTranslocations()`.
* New `filterColinearRegions()` function.
* New `cleanGaps()` function that is guaranteed to return only the intervals
  between the input ranges.
* The `GBreaks()` constructor now accepts three new parameters, `target`,
  `query` and `strand`, to construct `GBreaks` objects directly from `GRanges`
  objects.
* New `range()` methods for `GBreaks` objects, that runs `GRanges::range` on
  each pair of target/query _seqnames_, ignoring strand information.
* New `subsetByOverlaps()` range that combines regions overlapping by their
  _target_ or by their  _query_ ranges.

## Bug fixes

* `flagColinearAlignments()` now handles properly strandless ranges. (Issue #1)
* `swap()` now returns proper `GBreaks()` objects.

# GenomicBreaks 0.8.0

## Backwards-incompatible changes

* Remove `flagInterruptions`, which was nonsense.

## New functionalities

* New `isSorted()` method to properly test with `ignore.strand` set to `TRUE`.
* Default `plotApairOfChrs()` to the first _sequence level_ of the `GBreaks` object.
* `plotApairOfChrs()` now renders regions as blocks and not arrows as the strand
  information is encoded in the color and shape of the comparison bands. It
  also plots in light blue the blocks that are not matched.  Closes issues #3
  and #5.
* Added example data, see ?StructuralVariants and `vignette("Structural Variants",
  package = "GenomicBreaks") for details.

## Bug fixes

* In `flagInversions()`, check if input was sorted.  Closes Issue #2.
* `flagLongShort()` now handles the case where some annotations do not match.

# GenomicBreaks 0.7.1

* Fix namespace and variable bugs that were preventing `reverse()` to run.

# GenomicBreaks 0.7.0

* New `mergeSeqLevels()` function to concatenate sequence features, for instance
  before plotting.
* New `reverse()` method for `GBreaks` and `GRanges` objects.
* Really return a `GBreaks` object in `coalesce_contigs()`.
* Pass extra arguments from `plotApairOfChrs()` to `genoPlotR::plot_gene_map`.

# GenomicBreaks 0.6.0

* Add pairwise chromosome plot functions using the
  [`genoPlotR`](http://genoplotr.r-forge.r-project.org) package,
  see in particular `plotApairOfChrs()`.

# GenomicBreaks 0.5.3

* _pkgdown_ update.

# GenomicBreaks 0.5.2

* Greatly speed up `flagLongShort()`.

# GenomicBreaks 0.5.1

* Correct a variable name bug in `flagLongShort()`.
* Export the `GBreaks()` constructor.

# GenomicBreaks 0.5.0

* Add a `flagLongShort()` function to transfer annotations about chromosome arms.

# GenomicBreaks 0.4.0

* Use alignments of _Saccharomyces paradoxus_ to _S. cerevisiae_ as example data.
* Addition of a `GOC()` function to calculate Gene Order Conservation.

# GenomicBreaks 0.3.0

* Added the `leftInversionGaps()` function.

# GenomicBreaks 0.2.0

* Document the package with [`pkgdown`](https://pkgdown.r-lib.org/).
