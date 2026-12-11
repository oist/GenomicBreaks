# Class of a pair of consecutive ranges, from the name of the window of two
# ranges that they form (see windowPatterns.R): the name lists the ranges,
# called X and Y in target order, in query order, in upper case on the plus
# strand and in lower case on the minus strand.
allPossiblePairClasses <- data.frame(
  name = c("X Y", "y x",   "X y", "x Y", "y X", "Y x",   "x y", "Y X"),
  pair = c("Col", "Col",   "Inv", "Inv", "Inv", "Inv",   "Flp", "Flp"))

# For each range, the class of the pair that it forms with the next range, and
# the name of the window of these two ranges (NA when they are not one block
# on the query genome).  Pairs that are not one block on the query genome are
# scrambled (Scr), and the last range of each target sequence is a boundary
# (Bnd).  A range on the `*` strand is read on each strand in turn
# (experimental): the pair is colinear when one of the readings is, and its
# class is NA when the readings give different classes otherwise.  Ranges of
# width zero are placed between the two bases that surround them (see
# precedeZW()).

classifyPairs <- function(gb, tol = Inf) {
  la <- windowLookAhead(gb, 2)
  classOf <- allPossiblePairClasses$pair
  names(classOf) <- allPossiblePairClasses$name
  # Names of the pairs, with the ranges on the `*` strand read on strand s
  nameAs <- function(s) {
    strand <- unlist(la$strand, use.names = FALSE)
    strand[strand %in% "*"] <- s
    la$strand <- relist(strand, la$strand)
    nameWindows(la, 2, tol)
  }
  plus  <- nameAs("+")
  minus <- nameAs("-")
  # The name of the pair: the same in both readings, or the colinear one
  name <- rep(NA_character_, length(plus))
  same <- (plus == minus) %in% TRUE
  name[same] <- plus[same]
  colinearAsPlus  <- classOf[plus]  %in% "Col"
  colinearAsMinus <- classOf[minus] %in% "Col"
  name[colinearAsMinus] <- minus[colinearAsMinus]
  name[colinearAsPlus]  <- plus[colinearAsPlus]
  pairs <- unname(classOf[name])
  pairs[is.na(plus)] <- "Scr"                     # Not one block on the query
  pairs[lengths(unique(la$tseq)) != 1L] <- "Bnd"  # Last range of a target sequence
  DataFrame(pairs = factor(pairs, levels = c("Col", "Inv", "Flp", "Scr", "Bnd")),
            name  = name)
}

# For each range, whether it is colinear with the next range: the class of
# the pair is `Col` (the window of two ranges reads `X Y` or `y x`, in one of
# the readings of the ranges on the `*` strand).  Used by bridgeRegions().

colinearWithNext <- function(gb, tol = Inf) {
  if (length(gb) == 0) return(logical(0))
  classifyPairs(gb, tol)$pairs %in% "Col"
}

#' Flag successive entries of a `GBreaks` object
#'
#' Scans a sorted [`GBreaks`] object and issues a flag describing the relation
#' between the current entry and the next entry.
#'
#' Because the object is sorted, the next entry on the _target_ genome is by
#' definition following the current one unless the end of the sequence feature
#' (contig, scaffold, …) is reached.  The two _target_ ranges can be on the
#' same strand or on opposite strands.  No difference is made between `+/-`
#' and `-/+` orientations because it will be arbitrary unless the sequence
#' features of both genomes are oriented, as in the case of comparing
#' chromosomal assemblies of related species.
#'
#' The flag depends on the order of the two entries on the _query_ genome and
#' on their strands, which the name of the window of two ranges that they form
#' summarises: the ranges, called `X` and `Y` in _target_ order, are listed in
#' _query_ order, in upper case on the plus strand and in lower case on the
#' minus strand (see [`structuralVariantPatterns()`] for this notation).
#' `Col` (`X Y` or `y x`) signals colinearity with the next entry, `Inv`
#' (`X y`, `x Y`, `y X` or `Y x`) a change of strand between two neighbours,
#' as at one end of an inversion, and `Flp` (`x y` or `Y X`) that the order of
#' the entries is as if one hand jumped over the other one.  When the _query_
#' ranges are not next to each other, a `Scr` flag, for _scrambled_, is
#' issued.  Lastly, `Bnd` (for _boundary_) signals that there is no pair to
#' analyse because the current entry is the last one for the current sequence
#' level on the _target_ genome.  The strand of the _query_ ranges is ignored.
#'
#' @section Junctions that structural variants do not explain:
#' [`findSVs()`] finds the ranges that match the pattern of a structural
#' variant, and [`iterateSVs()`] removes them until none is found.  The
#' object that remains (`metadata(x)$remaining`) is coalesced, so that none
#' of its pairs is colinear (with the same `tol`): each of them, apart from
#' the boundaries, is a junction of the _target_ genome that no structural
#' variant explains, and `flagPairs()` tells them apart.  An `Inv` pair is a
#' change of
#' strand between two ranges that are neighbours on both genomes, as at the
#' breakpoint of an inversion whose other breakpoint is not seen, for instance
#' because it is beyond the end of a sequence.  The ranges of a `Flp` pair
#' are neighbours on both genomes in opposite orders, as in an exchange of two
#' ranges that lacks the colinear flanks of a transposition.  The ranges of a
#' `Scr` pair are not neighbours on the _query_ genome.
#'
#' @param gb A `GBreaks()` object.
#' @param tol Ranges separated by more than `tol` unaligned bases on either
#'        genome are not considered next to each other.
#' @param details If `TRUE`, adds a `pairsPattern` column holding the
#'        name of the window of two ranges (for instance `X Y`), or `NA` when
#'        the two ranges are not next to each other or when the class is
#'        undetermined.
#'
#' @section Unstranded ranges (experimental):
#' A pair that involves a range on the `*` strand is flagged `Col` when its
#' ranges are adjacent on the _query_ genome in an order compatible with
#' colinearity, `Scr` when they are not adjacent, and `NA` when they are
#' adjacent but their class depends on the unknown strand (`Inv` or `Flp`).
#' This behaviour may change in future versions.
#'
#' @return Returns the `GBreaks` object with an extra `pairs` metadata column,
#' and a `pairsPattern` column if `details` is `TRUE`.
#' This `pairs` column is a factor of all flags, so that `table(gb$pairs)`
#' always returns a vector of the same length, reporting `0` when necessary.
#' This allows to easily aggregate results from multiple objects.
#'
#' @family Colinearity functions
#' @family Structural variants
#'
#' @examples
#' flagPairs(exampleInversion)
#' flagPairs(exampleTranslocation)
#'
#' # How the pair classes are defined:
#' GenomicBreaks:::allPossiblePairClasses
#'
#' # The junctions that structural variants do not explain: an inversion at
#' # the end of a sequence has one flank only, and matches no pattern.
#' gb <- permutationVectorToGBreaks(c(1, 2, -3, 4, -5))
#' # Scale 0: the ranges of this example are narrower than the default scales.
#' sv <- iterateSVs(gb, scales = 0)
#' sv
#' flagPairs(metadata(sv)$remaining)
#' table(flagPairs(metadata(sv)$remaining)$pairs)
#'
#' @export

flagPairs <- function (gb, tol = Inf, details = FALSE) {
  if (length(gb) >= 2 && isFALSE(isSorted(gb)))
    stop ("Can not run on non-sorted objects.")
  if (length(gb) == 0) {
    gb$pairs <- factor(character(0), levels = c("Col", "Inv", "Flp", "Scr", "Bnd"))
    if (isTRUE(details)) gb$pairsPattern <- character(0)
    return(gb)
  }
  pairs <- classifyPairs(gb, tol)
  gb$pairs <- pairs$pairs
  if (isTRUE(details)) gb$pairsPattern <- pairs$name
  gb
}
