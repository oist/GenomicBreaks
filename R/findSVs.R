#' Find structural variants
#'
#' Finds the structural variants that explain the order and orientation of the
#' aligned ranges of a [`GBreaks`] object, and reports each of them as one
#' range that covers the rearranged ranges on each genome, with the regions
#' where its breakpoints can be.
#'
#' @details `findSVs()` matches patterns in windows of consecutive ranges on the
#' _target_ genome.  A window starts and ends with a _flank_, `X` and `Y`; the
#' ranges between the flanks are the _rearranged_ ranges, called `A`, `B`,
#' `C`... in _target_ order.  The pattern of the window is the order of its
#' ranges on the _query_ genome, read in the direction of the flanks, with each
#' range in upper case when it has the same orientation as the flanks and in
#' lower case otherwise.  For instance, `X a Y` is the pattern of an inversion:
#' `A` is between `X` and `Y` on both genomes, in the opposite orientation.
#'
#' A structural variant is an inversion (`type` `Inv`) or a transposition
#' (`Tra`).  Its `name` is the kind of pattern in which it was found, followed
#' by the pattern of the rearranged ranges, read in the direction of its
#' flanks.  Its strand is the strand of its rearranged ranges, as for the
#' ranges of any `GBreaks` object: an inversion is on the strand opposite to
#' its flanks, and a transposition on the strand of its moved range, so that
#' plots draw them as they draw the alignments.  The patterns are listed by
#' [`structuralVariantPatterns()`], and structural variants without a pattern
#' are not found; `iterateSVs()` reports the ranges that it drops as
#' _unexplained_ structural variants (`Unx`, see the section _Scales_):
#'
#' - `Inv a`: inversion of one range.
#' - `Twi a b`: twin inversions, two inverted neighbours that may share a
#'   breakpoint: the junction between them is one breakpoint region, which
#'   can hold one breakpoint of both inversions or two close breakpoints.
#' - `Dbl b c A` and `Dbl C a b`: two overlapping inversions.
#' - `Tpl` and one of 26 patterns: three overlapping inversions.
#'
#'   Twin, double and triple inversions are resolved: each of their two or
#'   three inversions is one structural variant of type `Inv`, with its own
#'   breakpoint regions (see the section _Overlapping inversions_).
#' - `Tra`: transposition of one range, `Tra A`, or `Tra a` when the moved
#'   range is also inverted (see the section _Transpositions_).  When a range
#'   is moved over a single range (_target_ `X A B Y`, _query_ `X B A Y`),
#'   either of them can be seen as moved: the smaller one is reported.  When
#'   they have the same size, the structural variant covers both, and is named
#'   `Tra B A`.  When the flanks of the two places where the moved range is
#'   seen are on opposite strands, the moved range has the orientation of its
#'   flanks at one place and the opposite one at the other: the structural
#'   variant is named `Tra Aa` (see the section _Transpositions_).
#'
#' `removeSVs()` removes the rearranged ranges of the structural variants found
#' by `findSVs()`, and coalesces the ranges that become colinear, which can
#' reveal larger structural variants.  It also takes the structural variants
#' of `iterateSVs()`, which have no `index` column: it then removes the ranges
#' of `gb` that lie within them on the _target_ genome, which are their
#' rearranged ranges and those of the structural variants that they contain.
#' This can for instance remove the unexplained structural variants (`Unx`)
#' from an alignment before plotting it.  `iterateSVs()` coalesces `gb`, then
#' alternates `findSVs()` and `removeSVs()` until no structural variant is
#' found.  The structural variants of a later iteration can contain those of
#' earlier ones.
#'
#' @section Scales:
#' Alignments that match no pattern, for instance two short alignments from
#' elsewhere in the same gap, keep larger ranges apart, and hide the structural
#' variants that these ranges form.  With several `scales`, `iterateSVs()`
#' iterates at each scale in turn: before the iterations of a scale, the ranges
#' that remain and are narrower than the scale on either genome are dropped,
#' and the rest is coalesced.  A range that is alone on its sequence on both
#' genomes is not dropped, as it keeps no ranges apart.  Ranges are therefore
#' dropped only once the patterns have failed to explain them, and the
#' structural variants narrower than a scale are still found at the lower
#' scales.  The `scale` column gives the scale at which each structural
#' variant was found.
#'
#' The default scales, 0, 250, 500, 1000, 2000, 4000 and 8000 bases, are
#' experimental.  They were chosen on one alignment of _Oikopleura_ genomes
#' and tested on another: in both, the largest inversions (0.75 to 1 Mb) were
#' missed at the scale 0 and found at the scales 500 to 4000.  `scales = 0`
#' drops nothing.  The scales are numbers of bases: in objects whose ranges
#' are narrower than 250 bases, such as the examples of this package, the
#' default drops every range that remains after the scale 0, except the ranges
#' alone on their sequence on both genomes.  Use smaller scales, or
#' `scales = 0`, for such objects.
#'
#' Each dropped range is reported as an _unexplained_ structural variant, of
#' type and name `Unx`.  Its ranges are those of the dropped range on each
#' genome, and its strand is the strand of the dropped range, as it has no
#' flanks.  Its breakpoint regions are the bases between the dropped range
#' and its neighbours on each genome, in the object from which it was
#' dropped: as that object is coalesced, the genomes differ at each of these
#' junctions, in a way that no pattern describes.  Two neighbours dropped at
#' the same scale share the region between them, and a range that is alone
#' on its sequence on one genome has no breakpoint region on that genome.
#' Its `scale` is the scale at which it was dropped, and its `iteration` is 0:
#' the ranges are dropped before the first iteration of a scale.  A range that remains
#' because no pattern explains it is dropped like the others when it is
#' narrower than a later scale, whatever it is: the remaining object is the
#' one to look at before raising the scales.
#'
#' @section Overlapping inversions:
#' The patterns of twin, double and triple inversions are made of two or three
#' inversions, each of which is reported.  For instance, the _target_ genome
#' `X A B C Y` becomes `X b a C Y` by the inversion of `A B`, then `X b c A Y`
#' by the inversion of `a C`.  On the _target_ genome, the first inversion has
#' its breakpoints at the junctions `X|A` and `B|C`, and the second one at
#' `A|B` and `C|Y`; on the _query_ genome, at `X|b` and `c|A`, and at `b|c` and
#' `A|Y`.
#'
#' - The inversions of one pattern have the same `name`, the same strand and
#'   the same `index`: the rearranged ranges of the pattern.
#' - On each genome, the range of an inversion goes from its first to its last
#'   breakpoint region.  As the inversions overlap, the ranges of one
#'   inversion on the two genomes do not hold the same alignments: above, the
#'   first inversion spans `A B` on the _target_ genome and `b c` on the
#'   _query_ genome.
#' - Each junction of a pattern is a breakpoint of one of its inversions,
#'   unless a breakpoint is reused: an inversion and its two breakpoint
#'   regions on each genome are then one cycle of the breakpoint graph.  The
#'   two inversions of `Twi a b` share their middle junction, which holds
#'   one breakpoint of both, or two breakpoints close enough to fall in one
#'   region.  In the 8
#'   patterns of triple inversions with 4 central ranges, five junctions serve
#'   six breakpoints: one inversion has two regions on each genome, and the
#'   two others have three regions on one of the genomes, where one of their
#'   breakpoints reuses a junction made by the other and can be in either of
#'   the two regions that they share.
#'
#' @section Breakpoint regions:
#' Each junction between two ranges of a structural variant that are neighbours
#' on one genome is a breakpoint.  The DNA breakpoint is in the bases between
#' the two ranges, which [`GenomicRanges::pgap()`] computes, as a range of width
#' zero when the two ranges are adjacent.  The `tbreaks` and `qbreaks` columns
#' hold these regions on the _target_ and the _query_ genomes, sorted along each
#' genome:
#'
#' - For an inversion, they are its two breakpoints (see the section
#'   _Overlapping inversions_ for the reused ones).  For a swap of two
#'   neighbours, they go from the junction with `X` to the junction with `Y`.
#' - For the other transpositions, they are the junctions of the _payload
#'   region_ (`U|A` and `A|V` on the _target_ genome, `U|V` on the _query_
#'   genome) and of the _site_ (`X|Y` on the _target_ genome, `X|A` and `A|Y`
#'   on the _query_ genome), when seen (see the section _Transpositions_).
#' - For an unexplained structural variant, they are the junctions of the
#'   dropped range with the previous and the next range on each genome: two
#'   regions, or fewer when the range is the first or the last of a sequence,
#'   or farther than `tol` from its neighbour.
#'
#' With `iterateSVs()`, the breakpoint regions of the structural variants found
#' after the first iteration are computed once the earlier ones are removed,
#' and can contain their ranges.
#'
#' @section Transpositions:
#' The word names the change of position of a range between the two genomes,
#' on one sequence or between sequences, whatever its mechanism.  For
#' instance, two insertions of one transposable element at different places,
#' one in each genome, can be paired by a one-to-one alignment and seen as a
#' transposition.
#'
#' A range `A` that moved between the two genomes is seen at two places:
#'
#' ```
#' Target genome:  X Y . . . U A V
#' Query genome:   X A Y . . . U V
#' ```
#'
#' - Its _payload region_ is three consecutive ranges `U A V` on one _target_
#'   sequence, such that `U` and `V` are on the same strand and would be
#'   colinear if `A` were removed.
#' - Its _site_ is two consecutive ranges `X Y` on one _target_ sequence, on
#'   the same strand, such that `A` is between them on the _query_ genome, and
#'   that `X A Y` would be colinear if `A` were on the same strand as `X` and
#'   `Y`.
#'
#' The site is the payload region of the _query_ genome, and swapping the
#' genomes exchanges the two.  `A` can be on either strand, and on any
#' sequence.  When one genome has no context for `A`, for instance when it is
#' alone on its sequence, only one of the two places is seen.
#'
#' When the ranges between the two places of `A` are one range `B`, as after
#' coalescing, `A` and `B` are _exchanged_: moving `A` over `B` and moving `B`
#' over `A` explain the same difference between the genomes, and each of the
#' two ranges is a flank of a place of the other.  The smaller one is then
#' reported as the moved range, the size of a range being the sum of its
#' widths on the two genomes; the larger one is colinear with its flanks once
#' the smaller one is removed.  Exchanged ranges of the same size are both
#' reported, as one structural variant (`Tra B A`) when they are neighbours
#' on both genomes.
#'
#' More generally, moving `A` from one place to the other and moving the
#' ranges that lie between its two places the other way explain the same
#' difference.  A moved range that is larger than the ranges between its two
#' places is therefore not reported: which of them moved is in doubt.  It
#' remains in the object, where it can become colinear with its flanks, or
#' be exchanged with a single range, once the ranges between its places are
#' removed.  The ranges between the two places are known on the _target_
#' genome when the site is on the sequence of `A`, and on the _query_ genome
#' when the flanks of the payload region are on the _query_ sequence of `A`.
#'
#' The name of a transposition compares the strand of the moved range with
#' the strand of its flanks: `Tra A` when they are the same, `Tra a` when the
#' moved range is inverted.  Whatever its name, a transposition is on the
#' strand of its moved range.  When both places are seen, the flanks of the
#' payload region and the flanks of the site can be on opposite strands: the
#' moved range then reads `A` at one place and `a` at the other, and the
#' transposition is named `Tra Aa`.  This happens when another rearrangement
#' inverted one of the two places, and whenever the two places are on
#' different sequences that are aligned in opposite orientations.  As the
#' orientation of a sequence such as a contig is arbitrary, the names of the
#' transpositions between sequences (`Tra A`, `Tra a` or `Tra Aa`) tell
#' nothing on the orientation of the move, unless the sequences were
#' oriented.
#'
#' @section Limitations:
#' - The patterns are those of a one-to-one alignment, where no two ranges
#'   overlap on either genome, such as an alignment reduced with `last-split`
#'   on both genomes.  Two ranges that overlap are not seen as neighbours: in
#'   a one-to-many or many-to-one alignment, where ranges overlap on one
#'   genome, they keep apart the pieces of the structural variants.
#'   `findSVs()`, `iterateSVs()` and [`findWindows()`] warn when ranges
#'   overlap.
#' - Colinear neighbours hide the patterns that they are part of: coalesce
#'   them first with [`coalesce_contigs()`], as `iterateSVs()` does.
#' - The windows whose pattern is not in the list are not found.
#'   [`findWindows()`] reports the windows of an object whatever their
#'   pattern.
#' - Inversions next to the end of a sequence are not found: as one of their
#'   flanks is missing, no pattern describes them.  [`flagPairs()`] classifies
#'   the junctions that remain after `iterateSVs()`.
#' - The structural variants found in one call can overlap.  `removeSVs()`
#'   removes all their rearranged ranges.
#' - A transposition tells that a range and its flanks are in different
#'   orders on the two genomes, not which of them moved.  A moved range is
#'   compared with the ranges between its two places only when both places
#'   are seen on one sequence: the others are reported whatever their size.
#'   Read the wide transpositions with care.
#'
#' @section Unstranded ranges (experimental):
#' Inversions never involve ranges on the `*` strand.  Transpositions can:
#' ranges on the `*` strand are considered adjacent in either direction.  When
#' the moved range or its flanks are on the `*` strand, the name of the
#' structural variant is `NA`, as the orientation of the moved range relative
#' to its flanks is unknown: this is the only case where a structural variant
#' has no name.  When orientation is unknown, moving one range
#' over a segment can not be told apart from moving the segment over the
#' range, so that more ranges are found to be moved: for instance, with the
#' _target_ genome `X Y U A V` and the _query_ genome `X A Y U V`, `Y` and `U`
#' are found to be moved in addition to `A`.  This behaviour may change in
#' future versions.
#'
#' @param gb A [`GBreaks`] object, sorted (see [`isSorted()`]) except for
#'        `iterateSVs()`.
#' @param tol Ranges separated by more than `tol` unaligned bases are not
#'        considered adjacent: the consecutive ranges of a window, on both
#'        genomes, and the ranges that must be adjacent in a payload region
#'        or at a site (see the section _Transpositions_).  `removeSVs()` and
#'        `iterateSVs()` also pass it to [`coalesce_contigs()`].
#' @param sv The structural variants found in `gb` by `findSVs()` or
#'        `iterateSVs()`, or the windows found in `gb` by [`findWindows()`].
#' @param maxIterations Maximal number of iterations at each scale.  A warning
#'        is issued when more structural variants remain to be found after the
#'        last one.
#' @param scales Numbers of bases, in increasing order (see the section
#'        _Scales_).  The default is experimental.
#'
#' @return `findSVs()` returns a `GBreaks` object with one range per structural
#' variant.  For an inversion, its _target_ range and its `query` range go
#' from the first to the last breakpoint region on each genome; for a
#' transposition, they are the moved range.  Its strand is the strand of its
#' rearranged ranges: for an inversion, the strand opposite to its flanks;
#' for a transposition, the strand of the moved range.  Metadata columns:
#'
#' - `score`: the width of the structural variant on the _target_ genome, as
#'   in the objects returned by [`coalesce_contigs()`];
#' - `type`: factor, with the levels `Inv`, `Tra` and `Unx`; only
#'   `iterateSVs()` reports unexplained structural variants (`Unx`);
#' - `name`: character (see Details);
#' - `tbreaks`, `qbreaks`: [`GenomicRanges::GRangesList`] objects of the
#'   breakpoint regions on each genome (see the section _Breakpoint regions_);
#' - `index`: an [`IRanges::IRanges`] object of the positions of the
#'   rearranged ranges in `gb`; the inversions of one pattern have the same.
#'
#' The structural variants are ordered by the position of their first
#' rearranged range.
#'
#' `removeSVs()` returns `gb` without the rearranged ranges of the structural
#' variants, coalesced.  For the structural variants of `iterateSVs(gb)`, the
#' result has the ranges of `metadata(sv)$remaining`.
#'
#' `iterateSVs()` returns the structural variants of all scales and
#' iterations, in the order in which they were found, with the columns
#' `iteration` (counted from 1 at each scale) and `scale` instead of `index`.
#' At each scale, the unexplained structural variants come first, with the
#' `iteration` 0 (see the section _Scales_).  Its metadata holds the object
#' that remains after the last iteration (`metadata(x)$remaining`).  The
#' remaining ranges and the unexplained structural variants are ranges of the
#' coalesced object, which can span several alignments of `gb`.
#'
#' @author Claude Opus 5.5 (Anthropic), prompted by Charles Plessy
#'
#' @family Structural variants
#'
#' @examples
#' findSVs(exampleInversion)
#' # The same, with the flanks on the minus strand of the query genome: the
#' # inverted range, and the inversion, are on the plus strand.
#' findSVs(reverse(exampleInversion, query = TRUE))
#' findSVs(exampleDoubleInversion1)
#' findSVs(exampleTranslocation)
#' # A range moved along one sequence (target: X Y U A V; query: X A Y U V)
#' findSVs(permutationVectorToGBreaks(c(1, 3, 4, 2, 5)))
#' # Coalescing Y and U leaves A and the merged range exchanged: the smaller
#' # one is reported as moved.
#' findSVs(coalesce_contigs(permutationVectorToGBreaks(c(1, 3, 4, 2, 5))))
#' # Two exchanged neighbours of the same size are one structural variant.
#' findSVs(permutationVectorToGBreaks(c(1, 3, 2, 4)))
#' # Moves seen at one place only: the moved range is alone on its query
#' # sequence, so that only its payload region is seen, or in the swapped
#' # object, only its site.
#' findSVs(exampleTranslocation)$tbreaks
#' findSVs(swap(exampleTranslocation, sort = TRUE))$tbreaks
#'
#' # Breakpoint regions
#' sv <- findSVs(exampleInversion)
#' sv$tbreaks
#' range(sv$tbreaks)
#'
#' # Nested inversions are found one after the other.
#' sv <- findSVs(exampleNestedInversions)
#' removeSVs(exampleNestedInversions, sv)
#' sv <- iterateSVs(exampleNestedInversions)
#' sv
#' # The score is the width on the target genome: the widest first
#' sv[order(score(sv), decreasing = TRUE)]
#'
#' # Scales: two short alignments that match no pattern keep the two halves
#' # of an inversion apart.
#' gb <- permutationVectorToGBreaks(c(1, -3, 5, 6, -2, 4), qsplit = c(4, 1, 1))
#' gb[3:4]       <- resize(gb[3:4], 20)
#' gb$query[3:4] <- resize(gb$query[3:4], 20)
#' gb
#' # Nothing is found at the scale 0.
#' iterateSVs(gb, scales = 0)
#' # At scale 50, they are dropped and reported as unexplained (Unx), with
#' # the regions between them and their neighbours.  The default scales, of
#' # 250 bases and more, would drop all the ranges of this example.
#' sv <- iterateSVs(gb, scales = c(0, 50))
#' sv
#' sv$tbreaks[sv$type == "Unx"]
#' # The alignment without them, for instance to plot it
#' removeSVs(gb, sv[sv$type == "Unx"])
#'
#' @importFrom S4Vectors decode findMatches metadata metadata<- queryHits
#' @importFrom S4Vectors splitAsList subjectHits
#' @importFrom methods as
#' @export

findSVs <- function(gb, tol = Inf) {
  if (length(gb) >= 2 && isFALSE(isSorted(gb)))
    stop("Can not run on non-sorted objects.")
  warnIfOverlapping(gb)
  matchSVs(gb, tol)
}

# findSVs() without its checks, for iterateSVs().

matchSVs <- function(gb, tol) {
  svRanges(gb, rbind(windowSVs(gb, tol), transpositionSVs(gb, tol)))
}

# The patterns are those of a one-to-one alignment: precede() and follow(),
# which tell the neighbours of a range, do not see two ranges that overlap as
# neighbours.  isDisjoint() sees no overlap with a zero-width range.

warnIfOverlapping <- function(gb) {
  overlap <- c(target = !isDisjoint(granges(gb), ignore.strand = TRUE),
               query  = !isDisjoint(granges(gb$query), ignore.strand = TRUE))
  if (any(overlap))
    warning("Some ranges of 'gb' overlap on the ",
            paste(names(overlap)[overlap], collapse = " and "), " genome",
            if (all(overlap)) "s",
            ": the patterns are those of a one-to-one alignment, and ranges ",
            "that overlap are not seen as neighbours.", call. = FALSE)
}

# The structural variants of a table (see svTable()), as a GBreaks object
# with their breakpoint regions.

svRanges <- function(gb, svs) {
  svs$type <- factor(svs$type, levels = svTypes)
  svs <- svs[order(svs$first, svs$last, svs$type), ]
  target <- unstrand(granges(gb))
  query  <- unstrand(granges(gb$query))
  rearranged <- IRanges(svs$first, svs$last)
  # The ranges of a structural variant are on one sequence of each genome.
  span <- function(r, positions) {
    spans <- range(extractList(r, positions))
    stopifnot(all(lengths(spans) == 1L))
    unlist(spans, use.names = FALSE)
  }
  # The bases between two ranges, whatever their order, as a range of width
  # zero when they are adjacent (or overlap).
  breaks <- function(r, from, to) relist(pgap(r[unlist(from)], r[unlist(to)]), from)
  sv <- GBreaks(target = span(target, svs$tidx), query = span(query, svs$qidx),
                strand = svs$strand)
  score(sv)  <- width(sv)
  sv$type    <- svs$type
  sv$name    <- svs$name
  sv$tbreaks <- breaks(target, svs$tfrom, svs$tto)
  sv$qbreaks <- breaks(query,  svs$qfrom, svs$qto)
  sv$index   <- rearranged
  sv
}

#' @rdname findSVs
#' @export

removeSVs <- function(gb, sv, tol = Inf) {
  if (is.null(sv$index)) {
    # Structural variants of iterateSVs(): the ranges of gb that lie within
    # them on the target genome are their rearranged ranges, and those of the
    # structural variants that they contain.
    within <- overlapsAny(granges(gb), granges(sv), type = "within", ignore.strand = TRUE)
    return(coalesce_contigs(gb[!within], tol = tol))
  }
  rearranged <- unlist(as(sv$index, "IntegerList"), use.names = FALSE)
  # A structural variant spans rearranged ranges, or all of them.
  if (length(rearranged) &&
      (max(rearranged) > length(gb) ||
       any(start(sv) < start(gb)[start(sv$index)] | end(sv) > end(gb)[end(sv$index)]) ||
       any(! start(sv) %in% start(gb)[rearranged])))
    stop("'sv' does not match 'gb': give the result of findSVs(gb).")
  coalesce_contigs(gb[! seq_along(gb) %in% rearranged], tol = tol)
}

#' @rdname findSVs
#' @export

iterateSVs <- function(gb, tol = Inf, maxIterations = 10,
                       scales = c(0, 250, 500, 1000, 2000, 4000, 8000)) {
  if (!is.numeric(scales) || length(scales) == 0 || anyNA(scales) ||
      any(scales < 0) || is.unsorted(scales, strictly = TRUE))
    stop("'scales' must be non-negative numbers in increasing order.")
  warnIfOverlapping(gb)
  gb <- coalesce_contigs(gb, tol = tol)
  found   <- list()
  search  <- TRUE   # Could the object hold structural variants not yet found?
  for (scale in scales) {
    # Drop the ranges that remain and are narrower than the scale: they are
    # the unexplained structural variants of this scale.  A range alone on its
    # sequence on both genomes keeps no ranges apart: it is not dropped.
    small <- (width(gb) < scale | width(gb$query) < scale) & !aloneOnItsSequences(gb)
    if (any(small)) {
      sv <- svRanges(gb, unexplainedSVs(gb, which(small), tol))
      sv$iteration <- rep(0L, length(sv))
      sv$scale     <- rep(scale, length(sv))
      found <- c(found, list(sv))
      gb <- coalesce_contigs(gb[!small], tol = tol)
      search <- TRUE
    }
    if (!search) next
    iteration <- 0L
    sv <- matchSVs(gb, tol)
    while (length(sv) > 0 && iteration < maxIterations) {
      iteration <- iteration + 1L
      sv$iteration <- rep(iteration, length(sv))
      sv$scale     <- rep(scale, length(sv))
      found <- c(found, list(sv))
      gb <- removeSVs(gb, sv, tol)
      sv <- matchSVs(gb, tol)
    }
    if (length(sv) > 0)
      warning("More structural variants remain after ", maxIterations,
              " iterations at scale ", scale, ".")
    search <- length(sv) > 0
  }
  if (length(found) > 0) {
    sv <- do.call(c, found)
  } else {
    sv <- sv[0]
    sv$iteration <- integer(0)
    sv$scale     <- scales[0]
  }
  sv$index <- NULL
  metadata(sv) <- list(remaining = gb)
  sv
}

# Is each range the only one on its sequence on both genomes?

aloneOnItsSequences <- function(gb) {
  tseq <- as.character(seqnames(gb))
  qseq <- as.character(seqnames(gb$query))
  as.vector(table(tseq)[tseq] == 1 & table(qseq)[qseq] == 1)
}

# How findSVs() works (internal functions)
#
# Each kind of structural variant is described by a DataFrame with one row
# per structural variant:
#  - first, last: the positions of its rearranged ranges in `gb`;
#  - strand: the strand of its rearranged ranges, as in any GBreaks object:
#    the strand opposite to its flanks for an inversion, the strand of the
#    moved range for a transposition, the strand of the dropped range for an
#    unexplained structural variant (for findWindows(), the strand of the
#    flanks of the window);
#  - type, name: see the help page;
#  - tfrom, tto: the positions of the two ranges of each of its junctions on
#    the target genome (IntegerList: one vector per structural variant);
#  - qfrom, qto: the same on the query genome;
#  - tidx, qidx: the positions of the ranges that its target range and its
#    query range span (IntegerList); by default, its rearranged ranges.
# findSVs() binds these tables and computes the ranges of the structural
# variants and their breakpoint regions.

svTable <- function(first = integer(0), last = integer(0), strand = character(0),
                    type = character(0), name = character(0),
                    tfrom = IntegerList(), tto = IntegerList(),
                    qfrom = IntegerList(), qto = IntegerList(),
                    tidx = as(IRanges(first, last), "IntegerList"), qidx = tidx) {
  DataFrame(first = first, last = last, strand = strand, type = type, name = name,
            tfrom = unname(tfrom), tto = unname(tto), qfrom = unname(qfrom), qto = unname(qto),
            tidx = unname(tidx), qidx = unname(qidx))
}

# Inversions of the windows of consecutive ranges whose names are in the table
# of patterns: one structural variant per simple inversion of the pattern (see
# patternReadings()).  The rearranged ranges are those of the whole window,
# so that the inversions of one window have the same `first` and `last`.  On
# each genome, an inversion spans the ranges between its first and its last
# junction; these ranges are consecutive on that genome, and the ranges of
# the two genomes are the same only when the inversion overlaps no other.

windowSVs <- function(gb, tol) {
  pat    <- patternReadings()
  widths <- sort(unique(pat$width))
  if (length(gb) < min(widths)) return(svTable())
  # The names of the windows of all widths, in one pass
  windows <- windowPatterns(gb, widths, tol)
  hits <- do.call(rbind, lapply(seq_along(widths), \(k) {
    i <- which(windows[[k]] %in% pat$window)
    DataFrame(start = i, width = rep(widths[k], length(i)), window = windows[[k]][i])
  }))
  if (nrow(hits) == 0) return(svTable())
  # Positions of the ranges of each window, in target order and in query order
  inTarget <- as(IRanges(hits$start, width = hits$width), "IntegerList")
  qrank    <- rank(unstrand(zeroWidthAsPoints(gb$query)), ties.method = "first")
  inQuery  <- inTarget[order(relist(qrank[unlist(inTarget)], inTarget))]
  # One row per inversion of each window: `h` is its window, `r` its row in
  # the table of the patterns.
  matches <- findMatches(hits$window, pat$window)
  h <- queryHits(matches)
  r <- subjectHits(matches)
  # The ranges at the given places of the window of each inversion, in the
  # order of one genome
  offset <- start(PartitioningByEnd(inTarget))[h] - 1L
  pick <- function(positions, places)
    relist(unlist(positions, use.names = FALSE)[rep(offset, lengths(places)) +
                                                  unlist(places, use.names = FALSE)], places)
  t <- pat$t[r]
  q <- pat$q[r]
  between <- function(junctions) as(IRanges(min(junctions) + 1L, max(junctions)), "IntegerList")
  # An inversion is on the strand opposite to its flanks (windows have flanks
  # on the plus or the minus strand).
  svTable(first  = hits$start[h] + 1L,
          last   = hits$start[h] + hits$width[h] - 2L,
          strand = unname(c("+" = "-", "-" = "+")[pat$strand[r]]),
          type   = rep("Inv", length(r)),
          name   = pat$name[r],
          tfrom  = pick(inTarget, t), tto = pick(inTarget, t + 1L),
          qfrom  = pick(inQuery,  q), qto = pick(inQuery,  q + 1L),
          tidx   = pick(inTarget, between(t)),
          qidx   = pick(inQuery,  between(q)))
}

# The ranges at the positions `i` of `gb`, which no pattern explains, as
# unexplained structural variants: one per range, on its own strand, as it has
# no flanks.  Its junctions are those with its neighbours on each genome: the
# previous and the next range, when they are on the same sequence and at most
# `tol` bases away.

unexplainedSVs <- function(gb, i, tol) {
  if (length(i) == 0) return(svTable())
  target <- unstrand(granges(gb))
  query  <- unstrand(granges(gb$query))
  # The junctions of the ranges at the positions `i` in the order `ord` of
  # one genome: the ranges on each side of each, as IntegerLists with one
  # element per position.
  junctions <- function(r, ord) {
    rank <- order(ord)
    n    <- length(r)
    # Before each range, then after it
    sv   <- rep(seq_along(i), 2)
    from <- c(rank[i] - 1L, rank[i])
    to   <- from + 1L
    keep <- from >= 1L & to <= n
    sv   <- sv[keep]
    from <- ord[from[keep]]
    to   <- ord[to[keep]]
    # distance() is NA between two sequences.
    adjacent <- (distance(r[from], r[to]) <= tol) %in% TRUE
    bySV <- factor(sv[adjacent], levels = seq_along(i))
    list(from = unname(splitAsList(from[adjacent], bySV)),
         to   = unname(splitAsList(to[adjacent],   bySV)))
  }
  tj <- junctions(target, seq_along(gb))
  qj <- junctions(query,  order(rank(zeroWidthAsPoints(query), ties.method = "first")))
  svTable(first = i, last = i, strand = as.character(strand(gb))[i],
          type  = rep("Unx", length(i)), name = rep("Unx", length(i)),
          tfrom = tj$from, tto = tj$to, qfrom = qj$from, qto = qj$to)
}

# Exchanged ranges among the moved ranges `A` (positions in `gb`), given the
# first range of their payload region (`u`) and of their site (`x`), or NA.
# The flanks of the places of a moved range are `U` and `V` (its neighbours
# on the target genome) and `X` and `Y` (its neighbours on the query genome).
# Two moved ranges are exchanged when each is a flank of a place of the
# other: moving the first over the second and moving the second over the
# first then explain the same difference between the genomes, and removing
# either makes the other colinear with its flanks.
#   Target: X A B Y      Query: X B A Y    (A: U A V = X A B, and site B Y;
#                                           B: U B V = A B Y, and site X A)
# The two ranges are neighbours on at least one genome; other ranges can lie
# between them on the other one.  Returns, for each moved range, whether one
# of the ranges with which it is exchanged is smaller.  The size of a range
# is its width on both genomes, so that the answer is the same when the
# genomes are swapped.

largerOfExchanged <- function(gb, A, u, x) {
  flanks <- cbind(u, u + 2L, x, x + 1L)        # Positions in gb
  k      <- matrix(match(flanks, A), ncol = 4) # Positions among the moved ranges
  size   <- (as.numeric(width(gb)) + as.numeric(width(gb$query)))[A]
  larger <- rep(FALSE, length(A))
  for (col in 1:4) {
    j <- which(!is.na(k[, col]))               # Ranges with a moved flank
    # Is the range a flank of a place of that flank?
    mutual <- rowSums(flanks[k[j, col], , drop = FALSE] == A[j], na.rm = TRUE) > 0
    j <- j[mutual]
    larger[j] <- larger[j] | size[k[j, col]] < size[j]
  }
  larger
}

# Moved ranges that are larger than the ranges between their two places.
# Moving a range from one place to the other and moving the ranges that lie
# between the two places the other way explain the same difference between
# the genomes; when the range is the larger of the two, calling it the moved
# one is doubtful, and it is not reported.  With one range between the two
# places, this is the rule on exchanged ranges (see largerOfExchanged()).
# The ranges between the two places are known:
#  - on the target genome when the site `X Y` is seen on the sequence of the
#    moved range `A`: the ranges from `Y` to the one before `A`, or from the
#    one after `A` to `X`;
#  - on the query genome when the payload region `U A V` is seen and `U V`
#    are on the query sequence of `A`: the ranges between `A` and the
#    junction `U|V`, in query order.
# Returns, for each moved range, whether it is larger than the ranges between
# its two places on one genome at least.  The size of a range is its width on
# both genomes, so that the answer is the same when the genomes are swapped.

largerThanCrossed <- function(gb, A, u, x) {
  size  <- as.numeric(width(gb)) + as.numeric(width(gb$query))
  tseq  <- as.character(decode(seqnames(gb)))
  qseq  <- as.character(decode(seqnames(gb$query)))
  # Sum of the sizes of the ranges at positions from..to of an order
  sums  <- function(cum, from, to) cum[to + 1L] - cum[from]
  # On the target genome
  onTarget <- (tseq[x] == tseq[A]) %in% TRUE
  from     <- ifelse(x < A, x + 1L, A + 1L)
  to       <- ifelse(x < A, A - 1L, x)
  crossedT <- ifelse(onTarget, sums(c(0, cumsum(size)), from, to), NA)
  # On the query genome, where the ranges of one sequence have consecutive
  # ranks
  qrank   <- rank(unstrand(zeroWidthAsPoints(gb$query)), ties.method = "first")
  onQuery <- (qseq[u] == qseq[A]) %in% TRUE
  rankU   <- qrank[u]
  rankV   <- qrank[u + 2L]
  rankA   <- qrank[A]
  before  <- rankA < pmin(rankU, rankV)
  from    <- ifelse(before, rankA + 1L,          pmax(rankU, rankV))
  to      <- ifelse(before, pmin(rankU, rankV),  rankA - 1L)
  crossedQ <- ifelse(onQuery, sums(c(0, cumsum(size[order(qrank)])), from, to), NA)
  (size[A] > crossedT) %in% TRUE | (size[A] > crossedQ) %in% TRUE
}

# Structural variants of the transpositions found by transpositionPlaces(): one
# per moved
# range `A`, seen at its payload region `U A V`, at its site `X Y`, or at both.
# Target: X Y . . . U A V  (junctions U|A, A|V and X|Y)
# Query:  X A Y . . . U V  (junctions U|V, X|A and A|Y)
# When Y . . . U is one range `B`, as after coalescing, `A` and `B` are
# exchanged: either can be seen as moved over the other, and both are found,
# each as a flank of a place of the other.  Only the smaller one is reported
# as moved (see largerOfExchanged()).  When they have the same size, both
# are, and the swaps of two neighbours (target X A B Y, query X B A Y) are
# one structural variant.

transpositionSVs <- function(gb, tol) {
  if (length(gb) < 3) return(svTable())
  tr <- transpositionPlaces(gb, tol)
  U <- which(!is.na(tr$payload))
  X <- which(!is.na(tr$site))
  A <- sort(unique(c(tr$payload[U], tr$site[X])))  # The moved ranges
  if (length(A) == 0) return(svTable())
  u <- U[match(A, tr$payload[U])]  # NA when the payload region is not seen
  x <- X[match(A, tr$site[X])]     # NA when the site is not seen
  # Of two exchanged ranges, the smaller one is the moved range.  A range
  # that is larger than the ranges between its two places is not reported.
  larger <- largerOfExchanged(gb, A, u, x) | largerThanCrossed(gb, A, u, x)
  A <- A[!larger]
  u <- u[!larger]
  x <- x[!larger]
  if (length(A) == 0) return(svTable())
  st    <- as.character(decode(strand(gb)))
  tseq  <- as.character(decode(seqnames(gb)))
  qnext <- precedeZW(gb$query, ignore.strand = TRUE)
  # Swaps: moved ranges A and B = A + 1 on one target sequence, in the same
  # orientation, with B just before A on the query genome (A just before B on
  # the minus strand).  A third moved range that follows is not merged.
  B    <- A + 1L
  swap <- (B %in% A & tseq[B] == tseq[A] & st[A] == st[B] &
             ((st[A] == "+" & qnext[B] == A) | (st[A] == "-" & qnext[A] == B))) %in% TRUE
  swap <- swap & ! c(FALSE, head(swap, -1))
  # The structural variant of each moved range, and their number
  variant   <- cumsum(! c(FALSE, head(swap, -1)))
  nVariants <- max(variant)
  # The junctions of each structural variant, without duplicates, sorted along
  # the genome by `key`.
  junctions <- function(e, i, j, key) {
    from <- pmin(i, j)
    to   <- pmax(i, j)
    keep <- ! duplicated(cbind(e, from, to))
    o    <- order(e[keep], key[keep])
    f    <- factor(e[keep][o], levels = seq_len(nVariants))
    list(from = splitAsList(from[keep][o], f), to = splitAsList(to[keep][o], f))
  }
  pu <- !is.na(u)
  px <- !is.na(x)
  ti <- c(u[pu], A[pu], x[px])
  tj <- c(A[pu], u[pu] + 2L, x[px] + 1L)
  qi <- c(u[pu], x[px], A[px])
  qj <- c(u[pu] + 2L, A[px], x[px] + 1L)
  qrank <- rank(unstrand(zeroWidthAsPoints(gb$query)), ties.method = "first")
  tJunctions <- junctions(variant[c(which(pu), which(pu), which(px))], ti, tj, pmin(ti, tj))
  qJunctions <- junctions(variant[c(which(pu), which(px), which(px))], qi, qj,
                          pmin(qrank[qi], qrank[qj]))
  # The strand of the flanks: transpositionPlaces() requires the two flanks of
  # a payload region, and the two of a site, to be on the same strand.  When
  # the flanks of the payload region and of the site are on opposite strands,
  # the moved range has the orientation of its flanks at one place and the
  # opposite one at the other: the strand of the flanks is undetermined, and
  # the structural variant is named `Tra Aa`.
  sPayload <- st[u]
  sSite    <- st[x]
  opposite <- (sPayload == "+" & sSite == "-") | (sPayload == "-" & sSite == "+")
  opposite <- opposite %in% TRUE     # FALSE when one of the places is not seen
  flanks   <- ifelse(is.na(u), sSite, ifelse(is.na(x) | sPayload == sSite, sPayload, "*"))
  # Structural variants are described by their first moved range.
  first    <- A[! duplicated(variant)]
  last     <- A[! duplicated(variant, fromLast = TRUE)]
  flanks   <- flanks[! duplicated(variant)]
  opposite <- opposite[! duplicated(variant)]
  moved    <- st[first]
  # No name when the moved range or its flanks are on the `*` strand.
  name <- ifelse(first != last, "Tra B A",
          ifelse(moved == "*",  NA_character_,
          ifelse(opposite,      "Tra Aa",
          ifelse(flanks == "*", NA_character_,
          ifelse(flanks == moved, "Tra A", "Tra a")))))
  # A transposition is on the strand of its moved range (of both ranges of
  # `Tra B A`, which are on the same strand).
  svTable(first = first, last = last, strand = moved, type = rep("Tra", nVariants),
          name = as.character(name),
          tfrom = tJunctions$from, tto = tJunctions$to,
          qfrom = qJunctions$from, qto = qJunctions$to)
}
