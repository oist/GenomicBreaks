#' Compute all flags
#'
#' Flag ranges that are at the beginning of a colinear duplet, or an inversion
#' or a translocation triplet.
#'
#' @param gb A `GBreaks` object.
#' @param tol Ranges separated by more than `tol` unaligned bases on either
#'        genome are not considered adjacent (passed to each flag function).
#' @param details If `TRUE`, adds a `flagArrangement` column holding the name
#'        of the arrangement found on the flagged ranges (for instance `X a Y`
#'        for `Inv`), and `NA` on the other ranges and on translocations.
#'
#' @section Unstranded ranges (experimental):
#' When adjacency on the _query_ genome is ambiguous, on ranges of the `*`
#' strand or when _query_ ranges overlap, a range can be both colinear with
#' the next one and the start of a payload region of [`flagTranslocations()`];
#' it is then flagged as colinear.  This behaviour may change in future
#' versions.
#'
#' @return Returns the `GBreaks` object with an extra `flag` metadata column,
#' and a `flagArrangement` column if `details` is `TRUE`.
#'
#' @family Flagging functions
#'
#' @examples
#' flagAll(exampleInversion)
#' flagAll(exampleDoubleInversion1, details = TRUE)
#'
#' @include flagColinearAlignments.R Translocations.R flagInversions.R
#' @importFrom S4Vectors decode
#' @export

flagAll <- function (gb, tol = Inf, details = FALSE) {
  if (length(gb) == 0) {
    gb$flag <- logical(0)
    if (isTRUE(details)) gb$flagArrangement <- character(0)
    return(gb)
  }
  gb$flag <- NA
  arrangement <- rep(NA_character_, length(gb))

  col <- flagColinearAlignments(gb, tol = tol, details = TRUE)
  Col <- col$colinear
  stopifnot(all(is.na(gb$flag[Col])))
  gb$flag[Col] <- "Col"
  arrangement[Col] <- col$colinearArrangement[Col]

  inv <- flagInversions(gb, tol = tol, details = TRUE)
  Inv <- inv$inv |> decode()
  stopifnot(all(is.na(gb$flag[Inv])))
  gb$flag[Inv] <- "Inv"
  arrangement[Inv] <- inv$invArrangement[Inv]

  Tra <- flagTranslocations(gb, tol = tol)$tra |> decode()
  # When adjacency is ambiguous, a range can be colinear with the next one and
  # also start a payload region: unstranded ranges are tested in both
  # directions (experimental), and when query ranges overlap, two ranges can
  # immediately precede the same range on the minus strand.  Colinearity takes
  # precedence.
  Tra[Tra & !is.na(gb$flag)] <- FALSE
  stopifnot(all(is.na(gb$flag[Tra])))
  gb$flag[Tra] <- "Tra"

  dbl <- flagDoubleInversions(gb, tol = tol, details = TRUE)
  Dbl <- dbl$Dbl |> decode()
  stopifnot(all(is.na(gb$flag[Dbl])))
  gb$flag[Dbl] <- "Dbl"
  arrangement[Dbl] <- dbl$DblArrangement[Dbl]

  twi <- flagTwinInversions(gb, tol = tol, details = TRUE)
  Twi <- twi$twi |> decode()
  stopifnot(all(is.na(gb$flag[Twi])))
  gb$flag[Twi] <- "Twi"
  arrangement[Twi] <- twi$twiArrangement[Twi]

  if (isTRUE(details)) gb$flagArrangement <- arrangement
  gb
}
