#' Patterns of structural variants
#'
#' Lists the patterns that [`findSVs()`] matches in windows of consecutive
#' ranges.
#'
#' A pattern is the order and orientation of the ranges of a window on the
#' _query_ genome, read in the direction of its flanks.  The flanks, `X` and
#' `Y`, are first and last; the rearranged ranges between them are called `A`,
#' `B`, `C`... in _target_ order, and are in lower case when they have the
#' opposite orientation to the flanks.  All the junctions of a window are
#' breakpoints: colinear neighbours are coalesced first (see
#' [`coalesce_contigs()`]).  Each pattern has two readings, one for each strand
#' of the _query_ genome on which the flanks can be.
#'
#' - `Inv`, inversion: `X a Y`.
#' - `Twi`, twin inversions: `X a b Y`, two neighbouring inversions that may
#'   share a breakpoint.
#' - `Dbl`, two overlapping inversions: `X b c A Y` (`A B C`, then `b a C`,
#'   then `b c A`) and `X C a b Y` (`A B C`, then `A c b`, then `C a b`).
#'   With flanks on the opposite strand, the same central ranges need three
#'   inversions.
#' - `Tpl`, three overlapping inversions: 26 patterns of 4 or 5 central
#'   ranges, enumerated by `data-raw/StructuralVariantPatterns.R`, which:
#'   1. need exactly three inversions;
#'   2. can not be explained by two rearrangements when a transposition of a
#'      segment, inverted or not, counts as one rearrangement, like an
#'      inversion;
#'   3. do not split into independent rearrangements;
#'   4. have their three inversions linked by partial overlaps in every
#'      shortest series of inversions that makes them: at least two of the
#'      three pairs of inversions overlap partially (they are neither disjoint
#'      nor nested).
#'
#'   8 patterns have 4 central ranges (5 junctions for the 6 breakpoints of 3
#'   inversions, so that two inversions share a breakpoint) and 18 have 5 (one
#'   breakpoint per junction).  No pattern
#'   of 3 central ranges qualifies: those that need three inversions can also
#'   be explained by one inversion and one transposition, except `X a b c Y`,
#'   which is three separate inversions.
#'
#' Transpositions are found by two other patterns, which are not windows of
#' consecutive ranges (see the section _Transpositions_ of [`findSVs()`]).
#'
#' @note The patterns depend on modelling choices.  A transposition counts as
#' one rearrangement, like an inversion: if it counted as two, as in models
#' that count the cuts and joins of the DNA, some windows of 4 central ranges
#' would be explained equally well by one inversion and one transposition.
#' The shortest series of inversions are not required to keep together the
#' ranges that are consecutive in both genomes, and most of the windows
#' contain such ranges.
#'
#' @return A [`S4Vectors::DataFrame`] with one row per pattern and the
#' columns:
#'
#' - `type`: factor, with the levels `Inv`, `Twi`, `Dbl` and `Tpl`;
#' - `name`: the name of the inversions that [`findSVs()`] finds with the
#'   pattern, such as `Dbl b c A`;
#' - `pattern`: the pattern with its flanks, such as `X b c A Y`;
#' - `permutation`: an [`IRanges::IntegerList`] of the position of each range
#'   of the window on the _query_ genome, in _target_ order, negative when it
#'   has the opposite orientation to the flanks, such as `1 4 -2 -3 5` (see
#'   [`permutationVectorToGBreaks()`]);
#' - `rearrangements`: the smallest number of rearrangements that produce the
#'   pattern;
#' - `inversions`: an [`IRanges::CharacterList`] of the central ranges that
#'   each inversion of the pattern spans on the _target_ genome, from its first
#'   to its last breakpoint, such as `A-B` and `B-C` for `X b c A Y` (see the
#'   section _Overlapping inversions_ of [`findSVs()`]).
#'
#' @author Charles Plessy; Claude Opus 5.5 (Anthropic), prompted by Charles
#' Plessy
#'
#' @family Structural variants
#'
#' @examples
#' p <- structuralVariantPatterns()
#' p
#' table(p$type)
#'
#' # The window of one pattern, and the inversions that it contains
#' gb <- permutationVectorToGBreaks(p$permutation[[which(p$name == "Dbl b c A")]])
#' gb
#' findSVs(gb)
#'
#' @importFrom IRanges CharacterList IntegerList
#' @importFrom S4Vectors DataFrame
#' @export

structuralVariantPatterns <- function() {
  tables  <- list(Inv = inversionPatterns,
                  Twi = twinInversionPatterns,
                  Dbl = doubleInversionPatterns,
                  Tpl = tripleInversionPatterns)
  v       <- unlist(unname(tables), recursive = FALSE)
  type    <- rep(names(tables), lengths(tables))
  pattern <- vapply(v, patternName, "", USE.NAMES = FALSE)
  # The central ranges between the first and the last junction of each
  # inversion on the target genome, such as "A-B"
  central <- function(inversion) {
    ranges <- LETTERS[c(min(inversion$t), max(inversion$t) - 1L)]
    paste(unique(ranges), collapse = "-")
  }
  inversions <- lapply(patternInversions[pattern], \(x) vapply(x, central, ""))
  DataFrame(type           = factor(type, levels = patternTypes),
            name           = paste(type, sub("^X (.*) Y$", "\\1", pattern)),
            pattern        = pattern,
            permutation    = IntegerList(unname(v)),
            rearrangements = unname(c(Inv = 1L, Twi = 2L, Dbl = 2L, Tpl = 3L)[type]),
            inversions     = CharacterList(unname(inversions)))
}

# The types of patterns, in the order of the levels of the `type` column of
# structuralVariantPatterns(), and the types of structural variants, in the
# order of the levels of the `type` column of findSVs().
patternTypes <- c("Inv", "Twi", "Dbl", "Tpl")
svTypes      <- c("Inv", "Tra", "Unx")

# The patterns of inversions, twin inversions and double inversions, as
# signed permutations read with the flanks on the plus strand (see
# R/windowPatterns.R).  The patterns of triple inversions
# (`tripleInversionPatterns`, in the same form) and the simple inversions of
# every pattern (`patternInversions`, see patternReadings()) are internal data
# (R/sysdata.rda), made by data-raw/StructuralVariantPatterns.R.
inversionPatterns       <- list("X a Y"     = c(1L, -2L, 3L))
twinInversionPatterns   <- list("X a b Y"   = c(1L, -2L, -3L, 4L))
doubleInversionPatterns <- list("X b c A Y" = c(1L,  4L, -2L, -3L, 5L),
                                "X C a b Y" = c(1L, -3L, -4L,  2L, 5L))

# The two readings of each pattern, as findSVs() matches them, with one row
# per simple inversion of the pattern (`patternInversions`): the name of the
# window as computed by windowPatterns() (`window`), its width, the name of
# the pattern, the strand of the flanks, and the junctions of the window where
# the breakpoints of the inversion are, on the target genome (`t`) and on the
# query genome (`q`).  Junction i is between the i-th and the (i + 1)-th range
# of the window, in target order or in query order.  An inversion has three
# junctions on a genome when it shares a breakpoint with another inversion of
# the pattern: the shared breakpoint is in one of the two junctions that it
# has in common with that inversion.  When the flanks are on the minus strand,
# the query genome is read in the other direction, which reverses the order of
# its junctions.

patternReadings <- function() {
  p     <- structuralVariantPatterns()
  width <- lengths(p$permutation, use.names = FALSE)
  minus <- vapply(as.list(p$permutation), \(v) patternName(otherStrandReading(v)), "")
  inversions <- patternInversions[p$pattern]
  n   <- lengths(inversions, use.names = FALSE)
  row <- rep(seq_len(nrow(p)), n)
  t   <- IntegerList(lapply(unlist(unname(inversions), recursive = FALSE), `[[`, "t"))
  q   <- IntegerList(lapply(unlist(unname(inversions), recursive = FALSE), `[[`, "q"))
  DataFrame(window = c(p$pattern[row], minus[row]),
            width  = rep(width[row], 2),
            name   = rep(p$name[row], 2),
            strand = rep(c("+", "-"), each = length(row)),
            t      = c(t, t),
            q      = c(q, sort(width[row] - q)))
}
