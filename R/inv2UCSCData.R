#' Represent inversions as UCSCData objects
#'
#' Scan a [`GBreaks`] object for inversions of one range between two flanks
#' (structural variants named `Inv a`, see [`findSVs()`]) and return UCSC track
#' object in
#' [`rtracklayer::UCSCData-class`] format for export in BED12 format with
#' a command such as `rtracklayer::export(x, "test.bed", "BED")`.  Each
#' inversion is shown with its flanks.
#'
#' @param gb A `GBreaks` object, sorted.
#'
#' @returns Returns a `UCSCData` object.
#'
#' @importFrom methods as
#' @export

inv2UCSCData <- function(gb) {
  sv <- findSVs(gb)
  # Inversions of one range between two flanks
  sv <- sv[sv$name %in% "Inv a"]
  if (length(sv) == 0) stop("No inversion found!")

  # Index of the first range (the left flank) in each inversion triplet.
  invPos <- start(sv$index) - 1L

  # Function to build one representation for one inversion
  triplet2line <- function(index, gb) {
    triplet <- c(index, index + 1, index + 2)
    gb[triplet]
    invObj <- range(gb[triplet], ignore.strand = TRUE)
    strand(invObj) <- strand(gb[triplet][2])
    invObj <- as(invObj, "UCSCData")
    invObj$blocks <-
      IRangesList(ranges(gb[triplet]) |> shift(1 - min(start(gb[triplet]))))
    invObj$thick <- ranges(gb[triplet][2])
    invObj@trackLine <- new( "BasicTrackLine", name = "Inversions"
                           , description = "GenomicBreaks inversions"
                           , visibility="full")
    names(invObj) <- as.character(gb[triplet][2])
    invObj$itemRgb <- "black"
    invObj
  }

  # Apply the function to all inversions and aggregate results.
  do.call(c, lapply(invPos, triplet2line, gb))
}
