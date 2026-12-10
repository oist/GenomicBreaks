#' Depth of alignment
#'
#' Reports, for each range of a `GBreaks` object and on each genome, the mean
#' number of alignments of another object that cover its bases.
#'
#' A one-to-one alignment keeps one alignment per base of each genome: of two
#' copies of a sequence, at most one is aligned, and nothing in the object
#' tells that the other exists.  The alignments from which it was reduced
#' tell it.  What the depth means depends on them:
#'
#' - _Many-to-one_ (each base of the _query_ genome is aligned at most once,
#'   as given by `lastal --split`): the depth on the _target_ genome is the
#'   number of regions of the _query_ genome whose best match is that range.
#'   Above 1, the range has more copies in the _query_ genome.  The depth on
#'   the _query_ genome is at most 1.
#' - _One-to-many_: the same with the genomes exchanged.
#' - _Many-to-many_: the depth on a genome is the number of similar sequences
#'   found in the other genome, whichever is the best.  It is high in
#'   repeats.
#'
#' In all cases a depth of 0 means no alignment: with many-to-many
#' alignments, a sequence without detectable similarity in the other genome.
#' In bridge regions and breakpoint regions, which are unaligned in the
#' one-to-one alignment, a depth above 0 tells that the sequence was aligned
#' and left out by the reduction.
#'
#' @section Structural variants and windows:
#' When `gb` has `tbreaks` and `qbreaks` columns, as the objects returned by
#' [`findSVs()`], [`iterateSVs()`] and [`findWindows()`], the breakpoint
#' regions that lie within a range are left out, so that the depth is the one
#' of the rearranged ranges: in a window of several central ranges, the
#' unaligned regions between them do not count.
#'
#' @param gb A [`GBreaks`] object: alignments, structural variants, windows,
#'        bridge regions...
#' @param m A [`GBreaks`] object of alignments between the same genomes that
#'        was not reduced to one-to-one (many-to-one, one-to-many or
#'        many-to-many), with the same sequence names.
#'
#' @return Returns `gb` with two more metadata columns: `tdepth`, the mean
#' depth of `m` over the range on the _target_ genome, and `qdepth`, the same
#' on the _query_ genome.  The depth of a range of width zero is `NA`.
#'
#' @note Experimental: the names of the function and of its columns may
#' change.
#'
#' @family Many-to-one functions
#'
#' @author Claude Fable 5.2 (Anthropic), prompted by Charles Plessy
#'
#' @examples
#' # A many-to-one alignment: the alignments of exampleColinear5, a second
#' # copy of its first range, inverted, and an alignment in its first bridge
#' # region.
#' m <- c(exampleColinear5,
#'        GBreaks(target = GRanges(c("chrA:100-190:-", "chrA:191-199:+")),
#'                query  = GRanges(c("chrB:1-91",      "chrB:591-599"))))
#' alignmentDepth(exampleColinear5, m)
#'
#' # Bridge regions: the first one was aligned to another place.
#' alignmentDepth(bridgeRegions(exampleColinear5), m)
#'
#' # Structural variants: depth of the inverted range.
#' alignmentDepth(findSVs(exampleInversion), exampleInversion)
#'
#' @importFrom methods is
#' @export

alignmentDepth <- function(gb, m) {
  target <- unstrand(granges(gb))
  query  <- unstrand(granges(gb$query))
  if (all(c("tbreaks", "qbreaks") %in% colnames(mcols(gb)))) {
    # Structural variants and windows: what remains of each range without its
    # breakpoint regions, as a GRangesList.
    target <- psetdiff(target, unstrand(gb$tbreaks))
    query  <- psetdiff(query,  unstrand(gb$qbreaks))
  }
  gb$tdepth <- meanDepth(target, granges(m),       "target")
  gb$qdepth <- meanDepth(query,  granges(m$query), "query")
  gb
}

# Mean number of ranges of `subject` that cover the bases of each element of
# `x`, a GRanges or a GRangesList object.  NA when the width is zero.  `genome`
# names the genome in warnings.

meanDepth <- function(x, subject, genome) {
  if (is(x, "GRangesList")) {
    covered <- unname(sum(relist(coveredBases(unlist(x, use.names = FALSE), subject, genome), x)))
    total   <- unname(sum(width(x)))
  } else {
    covered <- coveredBases(x, subject, genome)
    total   <- width(x)
  }
  depth <- covered / total
  depth[total == 0] <- NA_real_
  depth
}

# Sum, over the ranges of `subject`, of the number of bases that each shares
# with each range of `x`: the sum of the coverage of `subject` over the range.

coveredBases <- function(x, subject, genome) {
  l <- sameSeqlevels(x, subject, genome)
  x <- l[[1]]
  subject <- l[[2]]
  h <- findOverlaps(x, subject, ignore.strand = TRUE)
  shared <- pintersect(x[queryHits(h)], subject[subjectHits(h)], ignore.strand = TRUE)
  # as.numeric(): the sum can exceed the largest integer.
  unname(sum(splitAsList(as.numeric(width(shared)), factor(queryHits(h), levels = seq_along(x)))))
}

# Alignment files name only the sequences that are aligned, so that two
# objects of the same pair of genomes can differ by their sequence levels.
# Give both the union of the levels, which avoids a warning each time they are
# compared, and warn when they have none in common, which most often means
# that the genomes are not the same or are exchanged.

sameSeqlevels <- function(x, y, genome) {
  if (length(x) > 0 && length(y) > 0 && ! any(seqlevels(x) %in% seqlevels(y)))
    warning("The two objects have no sequence name in common on the ", genome,
            " genome.", call. = FALSE)
  levels <- union(seqlevels(x), seqlevels(y))
  seqlevels(x) <- levels
  seqlevels(y) <- levels
  list(x, y)
}

#' Alignments dropped by the reduction to one-to-one
#'
#' Returns the alignments of a many-to-one object that are absent from the
#' one-to-one object reduced from it, and tells for each of them whether the
#' one-to-one object kept another copy.
#'
#' In a many-to-one alignment, several regions of the _query_ genome can be
#' aligned to the same region of the _target_ genome.  The reduction to
#' one-to-one (`last-split --reverse`) keeps the best one, or none when two
#' are equally good, and also removes alignments whose place on the _target_
#' genome is uncertain.  An alignment is _dropped_ when no range of `gb`
#' overlaps it on both genomes, on the same strand.  Alignments that were
#' only shortened are not reported.
#'
#' For the copies on the _target_ genome, [`swap()`] a one-to-many alignment
#' and the one-to-one alignment, or use the many-to-one alignment computed
#' with the genomes exchanged.  The result is then oriented like the swapped
#' objects: `swap()` does not keep its columns.
#'
#' @param m A [`GBreaks`] object of many-to-one alignments: each base of the
#'        _query_ genome is aligned at most once.
#' @param gb The [`GBreaks`] object of the one-to-one alignments of the same
#'        genomes, usually reduced from `m`.
#'
#' @return Returns the dropped alignments of `m`, with the metadata columns:
#'
#' - `covered`: the fraction of the _target_ range that is aligned in `gb`,
#'   that is, to another region of the _query_ genome.  Near 1, another copy
#'   was kept; at 0, none was.
#' - `kept`: the position in `gb` of the range that covers most of the
#'   _target_ range, or `NA`.
#' - `qdist`: the distance on the _query_ genome between the dropped copy and
#'   the kept one; `NA` when they are on different sequences.
#' - `inverted`: `TRUE` when the dropped copy and the kept one are on
#'   opposite strands.
#'
#' @note Experimental: the names of the function and of its columns may
#' change.
#'
#' @family Many-to-one functions
#'
#' @author Claude Fable 5.2 (Anthropic), prompted by Charles Plessy
#'
#' @examples
#' # A many-to-one alignment: the alignments of exampleColinear5, a second
#' # copy of its first range, inverted, and an alignment in its first bridge
#' # region.
#' m <- c(exampleColinear5,
#'        GBreaks(target = GRanges(c("chrA:100-190:-", "chrA:191-199:+")),
#'                query  = GRanges(c("chrB:1-91",      "chrB:591-599"))))
#' droppedAlignments(m, exampleColinear5)
#'
#' @export

droppedAlignments <- function(m, gb) {
  # Ranges on each genome, with the same sequence levels in both objects.
  target <- sameSeqlevels(granges(m), granges(gb), "target")
  query  <- sameSeqlevels(unstrand(granges(m$query)), unstrand(granges(gb$query)), "query")
  # An alignment of m is kept when a range of gb overlaps it on both genomes,
  # on the same strand.  As no other alignment of m overlaps that range on
  # the query genome, this finds the alignment from which the range was
  # reduced, also when its ends differ.
  h <- findOverlaps(target[[2]], target[[1]])
  q1 <- query[[2]][queryHits(h)]
  q2 <- query[[1]][subjectHits(h)]
  both <- as.logical(seqnames(q1) == seqnames(q2)) &
          start(q1) <= end(q2) & end(q1) >= start(q2)
  isDropped <- ! seq_along(m) %in% subjectHits(h)[both]
  dropped <- m[isDropped]
  target[[1]] <- target[[1]][isDropped]
  query[[1]]  <- query[[1]][isDropped]
  # Bases of the target range of each dropped alignment that are aligned in gb.
  h <- findOverlaps(target[[1]], target[[2]], ignore.strand = TRUE)
  shared <- width(pintersect(target[[1]][queryHits(h)], target[[2]][subjectHits(h)],
                             ignore.strand = TRUE))
  dropped$covered <- unname(sum(splitAsList(as.numeric(shared),
                                            factor(queryHits(h), levels = seq_along(dropped))))) /
                     width(dropped)
  # The range of gb that shares most bases with each dropped alignment.
  o <- order(queryHits(h), -shared)
  first <- !duplicated(queryHits(h)[o])
  kept <- rep(NA_integer_, length(dropped))
  kept[queryHits(h)[o][first]] <- subjectHits(h)[o][first]
  dropped$kept <- kept
  has <- !is.na(kept)
  qdist <- rep(NA_integer_, length(dropped))
  qdist[has] <- distance(query[[1]][has], query[[2]][kept[has]])
  dropped$qdist <- qdist
  inverted <- rep(NA, length(dropped))
  inverted[has] <- as.logical(strand(target[[1]])[has] != strand(target[[2]])[kept[has]])
  dropped$inverted <- inverted
  dropped
}
