#' Coalesce Pairwise Alignments
#'
#' This algorithm take in a pairwise genome alignment, represented as a
#' collection of intervals in a _target_ genome paired with intervals in a
#' _query_ genome.  It reduces the number of pairs by coalescing pairs that are
#' within close proximity on the same strand (user determined).
#'
#' @details Two consecutive ranges are _colinear_ when they are consecutive on
#' the _query_ genome too, in the same orientation: the window that they form
#' reads `X Y`, or `y x` on the minus strand, in the notation of
#' [`flagTripleInversions()`].  Gaps wider than `tol` on either genome
#' interrupt colinearity, and the strand of the _query_ ranges is ignored.
#' Each run of colinear ranges becomes one range on each genome, from the
#' start of its first range to the end of its last one.  The examples use
#' [`flagColinearAlignments()`] to show the adjacency tests.
#'
#' @note Fragmented alignments arising from incorrect basecalls, misassembly or
#' misalignments can cause us to infer artificial breakpoints
#'
#' @section Unstranded ranges (experimental):
#' In an object that contains both oriented ranges and ranges on the `*`
#' strand, the latter are treated as _mapped regions_, such as those returned
#' by [`bridgeRegions()`]: the oriented ranges are coalesced, and a mapped
#' region that lies within a coalesced range on both genomes is absorbed by
#' it.  Other mapped regions are returned unchanged.  In an object where all
#' ranges are on the `*` strand, ranges are colinear when they are adjacent in
#' either direction.  This behaviour may change in future versions.
#'
#' @param gb [`GBreaks`] object of the pairwise alignment.
#' @param tol Unaligned region of width lesser than or equal to `tol` in both
#'        the reference and query case will be bridged in coalescing.
#' @param minwidth Remove the intervals whose width smaller than this value.
#'
#' @return Returns a new `GBreaks` object with a reduced number of alignments
#' fragments due to coalescion.  The returned object is sorted ignoring strand.
#' For convenience during analysis sessions, its _score_ is set to the width of
#' the ranges on the _target_ genome.
#'
#' @family Colinearity functions
#' @family modifier functions
#'
#' @author Charlotte West
#' @author Charles Plessy
#'
#' @examples
#' flagColinearAlignments(exampleColinear3, details = TRUE)
#' coalesce_contigs(exampleColinear3)
#'
#' # Target range [1] precedes target range [2]
#' precede(exampleColinear3)
#' # Query range [1] precedes query range [2]
#' precede(exampleColinear3$query)
#'
#' # Ranges on the minus strand
#' gb2 <- exampleColinear3 |> reverse() |> sort(ignore.strand = TRUE)
#' flagColinearAlignments(gb2, details = TRUE)
#' coalesce_contigs(gb2)
#'
#' # Target range [1] follows target range [2]
#' follow(gb2)
#' # Or, ignoring strand, target range [1] precedes target range [2]
#' precede(gb2, ignore.strand = TRUE)
#' # Query range [1] follows query range [2]
#' follow(gb2$query)
#'
#' # Coalescing strandless objects
#' gb3 <- exampleColinear3
#' gb4 <- gb2
#' strand(gb4) <- strand(gb3) <- "*"
#' coalesce_contigs(gb3)
#' coalesce_contigs(gb4)
#'
#' # Coalescing over mapped regions
#' br <- bridgeRegions(exampleColinear5)
#' br
#' gb5 <- c(exampleColinear5, br) |> sort(ignore.strand = TRUE)
#' coalesce_contigs(gb5)
#'
#' @export
#' @importFrom GenomicRanges GRanges
#' @import IRanges
#' @import Seqinfo
#' @importFrom S4Vectors first second
#' @importFrom stats na.omit
#' @include dist2next.R

coalesce_contigs <- function(gb, tol = Inf, minwidth = 0) {

  # Drop blocks that are narrower than `drop`

  gb <- gb[width(gb) >= minwidth]
  gb <- gb[width(gb$query) >= minwidth]

  if (length(gb) == 0) {
    gb <- GBreaks()
    gb$query <- GRanges()
    score(gb) <- integer(0)
    return(gb)
  }
  if (length(gb) == 1) {
    gb <- GBreaks(target = granges(gb), query = granges(gb$query))
    score(gb) <- width(gb)
    return(gb)
  }

  # Mapped regions (experimental): in an object that mixes oriented and
  # unstranded ranges, coalesce the oriented ranges and absorb the unstranded
  # ones that lie within a coalesced range on both genomes.  This does not rely
  # on adjacency tests, which fail with zero-width ranges.
  unstranded <- decode(strand(gb)) == "*"
  if (any(unstranded) && ! all(unstranded)) {
    coa    <- coalesce_contigs(gb[!unstranded], tol = tol, minwidth = minwidth)
    mapped <- GBreaks(target = granges(gb[unstranded]), query = granges(gb$query[unstranded]))
    hits   <- findOverlaps(granges(mapped), granges(coa), type = "within", ignore.strand = TRUE)
    qm <- mapped$query[queryHits(hits)]
    qc <- coa$query[subjectHits(hits)]
    inQuery <- as.character(seqnames(qm)) == as.character(seqnames(qc)) &
               start(qm) >= start(qc) & end(qm) <= end(qc)
    absorbed <- unique(queryHits(hits)[inQuery])
    if (length(absorbed) > 0) mapped <- mapped[-absorbed]
    score(mapped) <- width(mapped)
    return(GBreaks(sort(c(coa, mapped), ignore.strand = TRUE)))
  }

  # The rest of the algorithm assumes that the reference ranges are sorted
  gb <- sort(gb, ignore.strand = TRUE)

  # Colinear pairs: two consecutive ranges that form one block on the query
  # genome, read in the same orientation as on the target genome: "X Y" on
  # the plus strand and "y x" on the minus strand (see flagArrangements.R).
  # When all ranges are on the `*` strand, the orientation is unknown, and two
  # ranges that form one block on the query genome in either order are
  # colinear.
  la <- arrangementLookAhead(gb, 2)
  colinear <- if (all(unstranded)) {
    oneBlockWindows(la, 2, tol)
  } else {
    nameWindows(la, 2, tol) %in% c("X Y", "y x")
  }

  # Each run of colinear ranges becomes one range on each genome, from the
  # start of its first range to the end of its last one.  The runs are the
  # same on both genomes, so the target and query ranges stay paired.
  run    <- cumsum(c(TRUE, !head(colinear, -1)))
  target <- unlist(range(split(granges(gb), run)), use.names = FALSE)
  query  <- unlist(range(split(unstrand(granges(gb$query)), run)), use.names = FALSE)
  coa <- GBreaks(target = target, query = query)
  score(coa) <- width(coa)
  sort(coa, ignore.strand = TRUE)
}
