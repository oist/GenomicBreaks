#' Ordering permutation for _query_ relative to _target_
#'
#' Computes a permutation which rearranges the sequence levels of the _query_
#' genome so that it reflects the order in which we see the matches on a
#' pairwise plot.
#'
#' This is done by computing the average midpoint position of the _query_ ranges
#' on the _target_ genome for each seqlevel, matched by the width of the
#' _target_ ranges, so that long matches have more importance.  This avoids
#' spurious ordering due to short matches in the subtelomeric regions.
#'
#' @note The order only makes sense relative to a single sequence level of the
#' _target_ genome, so the function will stop with error if there was more
#' than one.
#'
#' @param gb A [`GBreaks`] object that has only one sequence level in use on the
#' _target_ genome.
#' @param DF A [`S4Vectors::DataFrame`] object representing the _target_ genome.
#' @param gr A [`GenomicRanges::GRanges`] object representing the _query_ genome.
#'
#' @returns Returns an integer vector of order permutations for the sequence
#' levels of the _query_ genome.
#'
#' @family seqlevel functions
#'
#' @author Charles Plessy
#'
#' @examples
#' gb       <- GRanges(c("chr1:101-180:+", "chr1:201-300:+",  "chr1:320-400:+"))
#' gb$query <- GRanges(c( "cgt8:1-100",      "ctg3:1-100",    "ctg5:1-100"))
#' gb <- GBreaks(gb)
#' # Sort alphabetically as if they were inherited from a BSgenome object
#' seqlevels(gb$query) <- c("ctg3", "ctg5", "cgt8")
#' seqlevels(gb$query)
#' # Sort by match positions on the target genome.
#' seqlevels(gb$query) <- seqlevels(gb$query)[orderQuerySeqLevels(gb)]
#' seqlevels(gb$query)
#'
#' @export

orderQuerySeqLevels <- function(gb) {
  seqlevels(gb)       <- seqlevelsInUse(gb)
  stopifnot (length(seqlevels(gb)) == 1) # Not ready for full objects
  seqlevels(gb$query) <- seqlevelsInUse(gb$query)
  gb$weight <- width(gb)
  gb$midpoint <- (as.numeric(start(gb)) + end(gb)) / 2
  grl <- split(gb, seqnames(gb$query))
  lapply(grl, \(gr) weighted.mean(gr$midpoint, gr$weight)) |> unlist() |> order()
}

#' @rdname orderQuerySeqLevels
#' @export

orderQuerySeqLevels_DF_GR <- function(DF, gr) {
  stopifnot (length(unique(DF$seqnames)) == 1) # Not ready for full objects
  seqlevels(gr) <- seqlevelsInUse(gr)
  DF$weight <- DF$end - DF$start + 1
  DF$midpoint <- (as.numeric(DF$start) + DF$end) / 2
  DFL <- split(DF, seqnames(gr))
  lapply(DFL, \(DF) weighted.mean(DF$midpoint, DF$weight)) |> unlist() |> order()
}

#' Orientation of _query_ sequences relative to _target_
#'
#' Computes which sequence levels of the _query_ genome would need to be
#' reverse-complemented so that their alignments run along the diagonal of a
#' pairwise plot.
#'
#' For each _query_ sequence level, the function computes the covariance of the
#' _target_ and _query_ coordinates of the aligned bases, as a sum over the
#' bases rather than a mean, separately with each _target_ sequence level, and
#' adds the results.  A negative sum means that the _query_ coordinates
#' decrease when the _target_ coordinates increase.  Each alignment is
#' approximated as a straight segment between the corners of its ranges, so
#' that the sum is the one of
#' `w * (t - mean_t) * (q - mean_q) + s * w^2 * v / 12` over the alignments,
#' where `w` and `v` are the widths of the _target_ and _query_ ranges, `t` and
#' `q` are their midpoints, `mean_t` and `mean_q` are the means of `t` and `q`
#' weighted by `w` among the alignments to the same _target_ sequence level,
#' and `s` is `1`, `-1` or `0` for the `+`, `-` and `*` strands.  The second
#' term is the covariance within the alignment: it orients the sequences that
#' have only one alignment, and is negligible when there are many.
#'
#' The orientation of the majority of the aligned bases, which is what
#' `last-dotplot --strands2=1` uses, does not reflect the order of the
#' alignments when a sequence carries an inversion that is longer than its
#' flanks.  The covariance gives more weight to the bases that are far from the
#' middle of the pair of sequences, so that such a sequence is oriented like
#' the regions that flank the inversion, and the inversion is shown as a
#' reversed segment on the diagonal.  For a central inversion between two
#' flanks of equal length, this holds as long as the inversion covers less than
#' about 79% of the aligned bases.
#'
#' The covariances are computed for each pair of _target_ and _query_ sequence
#' levels because the short alignments scattered between unrelated sequences
#' would otherwise have a large influence: their coordinates on a concatenated
#' _target_ genome are far from the mean.
#'
#' @param gb A [`GBreaks`] object.
#'
#' @returns Returns a named integer vector with one element per sequence level
#' in use in the _query_ genome, in the order of the sequence levels: `-1` for
#' the sequences that would need to be reverse-complemented, and `1` for the
#' others.
#'
#' @family seqlevel functions
#'
#' @seealso [`reverse()`] to reverse-complement the ranges, and
#' [`makeOxfordPlots()`], which uses this function to diagonalise its plots.
#'
#' @author Claude Opus 5.5 (Anthropic), prompted by Charles Plessy
#'
#' @examples
#' # A large inversion seen from the reverse strand: most of the aligned
#' # bases are on the plus strand, but the flanks are on the minus strand.
#' gb <- permutationVectorToGBreaks(c(-5, 2, 3, 4, -1))
#' gb
#' orientQuerySeqLevels(gb)
#'
#' # After reverse-complementing the query, the flanks are on the plus strand.
#' reverse(gb, query = TRUE)
#' orientQuerySeqLevels(reverse(gb, query = TRUE))
#'
#' @importFrom stats ave
#' @export

orientQuerySeqLevels <- function(gb) {
  seqlevels(gb$query) <- seqlevelsInUse(gb$query)
  weight <- as.numeric(width(gb))
  tmid   <- (as.numeric(start(gb))       + end(gb))       / 2
  qmid   <- (as.numeric(start(gb$query)) + end(gb$query)) / 2
  slope  <- c("+" = 1, "-" = -1, "*" = 0)[as.character(strand(gb))]
  pair   <- paste(seqnames(gb), seqnames(gb$query))
  centre <- \(x) x - ave(x * weight, pair, FUN = sum) / ave(weight, pair, FUN = sum)
  products <- weight * centre(tmid) * centre(qmid) +
              slope * weight^2 * width(gb$query) / 12
  covariances <- vapply(split(products, as.factor(seqnames(gb$query))), sum, numeric(1))
  orientation <- rep(1L, length(covariances))
  orientation[covariances < 0] <- -1L
  names(orientation) <- names(covariances)
  orientation
}
