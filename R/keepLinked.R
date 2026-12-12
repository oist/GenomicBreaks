#' Keep the alignments that are linked to others
#'
#' Removes the isolated alignments of a [`GBreaks`] object: it keeps the
#' alignments that have neighbours on both genomes, and the alignments that
#' cover a large part of a sequence.  In an Oxford plot
#' ([`makeOxfordPlots()`]), the isolated alignments are the dots scattered away
#' from the diagonals.
#'
#' Two alignments are _linked_ when, on the _target_ genome and on the _query_
#' genome, they are on the same sequence, at most `distance` bases apart, and
#' with at most `tween` other alignments between them.  Their orientation is
#' not considered: an inverted alignment is linked to its neighbours.  The
#' alignments that are linked to each other, directly or through other
#' alignments, form a group.  A group is kept when it has at least `count`
#' alignments, or when the widths of its alignments sum to at least half of
#' the length of their _target_ sequence or of their _query_ sequence, so that
#' the alignments of short sequences are not lost.  The sequences of unknown
#' length (see [`forceSeqLengths()`]) are not concerned by this second rule.
#'
#' This is the method of the `maf-linked` program of LAST
#' (<https://gitlab.com/mcfrith/last>), with the same default values.  Its
#' documentation explains that it removes alignments between non-homologous
#' insertions of homologous transposons (Frith, 2022).  `keepLinked()` was
#' written from that documentation, not from the code of `maf-linked`, and was
#' tested to keep the same alignments.
#'
#' @note The other alignments between two alignments are counted on each
#' genome after sorting the alignments by sequence, start and end.  When
#' several alignments have the same range on a genome, which can happen when
#' the alignment is not one-to-one, they are sorted like `maf-linked` was
#' observed to sort them: on the _target_ genome by the name of their _query_
#' sequence and their position on it, and on the _query_ genome by their
#' position in `gb`.
#'
#' @param gb A [`GBreaks`] object.
#' @param count Minimal number of alignments in a group.
#' @param distance Maximal number of bases between two linked alignments, on
#'        each genome.
#' @param tween Maximal number of other alignments between two linked
#'        alignments, on each genome.
#'
#' @return The `GBreaks` object without its isolated alignments.  The order of
#' the other alignments is not changed.
#'
#' @references Frith MC (2022). Paleozoic Protein Fossils Illuminate the
#' Evolution of Vertebrate Genomes and Transposable Elements. _Molecular
#' Biology and Evolution_ 39(4):msac068. \doi{10.1093/molbev/msac068}
#'
#' @author Claude Fable 5.2 (Anthropic), prompted by Charles Plessy
#'
#' @family modifier functions
#'
#' @examples
#' # Two alignments between chrA and chrB, and one between chrA and chrC.
#' exampleTranslocation
#' # The alignment with chrC is isolated.
#' keepLinked(exampleTranslocation, count = 2)
#' # With the default values, groups of two alignments are removed too.
#' keepLinked(exampleTranslocation)
#'
#' @importFrom igraph make_empty_graph add_edges components
#' @export

keepLinked <- function(gb, count = 3, distance = 1e6, tween = 5) {
  isNumber <- \(x) is.numeric(x) && length(x) == 1 && ! is.na(x) && x >= 0
  if (! isNumber(count) || ! isNumber(distance) || ! isNumber(tween))
    stop("'count', 'distance' and 'tween' must be single non-negative numbers.")
  if (length(gb) == 0) return(gb)

  group <- linkedGroups(gb, distance, tween)
  # The rule of the half, for the target ranges or for the query ranges.  The
  # groups are numbered from 1, so that the sums are in the order of the groups.
  coversHalf <- function(gr) {
    covered <- rowsum(as.numeric(width(gr)), group)[group, 1]
    half    <- seqlengths(gr)[as.character(seqnames(gr))] / 2
    ! is.na(half) & covered >= half
  }
  gb[tabulate(group)[group] >= count |
     coversHalf(granges(gb))         |
     coversHalf(gb$query)]
}

# For each alignment of gb, the number of its group of linked alignments
# (see ?keepLinked for the definition of the links).

linkedGroups <- function(gb, distance, tween) {
  n <- length(gb)
  # Order of the alignments on each genome.  The keys after the end of the
  # target range only sort the alignments of same range (see the note in
  # ?keepLinked); on the query genome, order() keeps them in the order of gb.
  torder <- order(as.integer(seqnames(gb)), start(gb), end(gb),
                  as.character(seqnames(gb$query)), start(gb$query), end(gb$query),
                  method = "radix")
  qorder <- order(as.integer(seqnames(gb$query)), start(gb$query), end(gb$query),
                  method = "radix")
  qrank  <- integer(n)
  qrank[qorder] <- seq_len(n)
  # An alignment can only be linked to the next ones on the target genome, as
  # long as at most `tween` others are between them.
  links <- lapply(seq_len(min(tween + 1, n - 1)), function(k) {
    one <- head(torder, -k)
    two <- tail(torder, -k)
    # The distance between ranges of different sequences is NA.
    linked <-
      GenomicRanges::distance(granges(gb)[one], granges(gb)[two], ignore.strand = TRUE) <= distance &
      GenomicRanges::distance(gb$query[one],    gb$query[two],    ignore.strand = TRUE) <= distance &
      abs(qrank[one] - qrank[two]) <= tween + 1
    linked <- which(linked)
    rbind(one[linked], two[linked])
  })
  graph <- make_empty_graph(n, directed = FALSE)
  if (length(unlist(links)) > 0) graph <- add_edges(graph, unlist(links))
  components(graph)$membership
}
