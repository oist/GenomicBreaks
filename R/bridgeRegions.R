#' Bridge regions
#'
#' Maps unaligned regions of the _target_ to the _query_ genome when they are
#' flanked by colinear regions.
#'
#' @note Because some aligned regions can be directly adjacent (no gaps), the
#' returned `GBreaks` object may contain ranges of width zero, where the _start_
#' coordinate is 1 nucleotide higher than the _end_ coordinate.
#'
#' @references The term \dQuote{bridge region} was introduced in: Plessy C,
#' Mansfield MJ, Bliznina A, Masunaga A, West C, Tan Y, Liu AW, Grašič J, Del
#' Río Pisula MS, Sánchez-Serna G, Fabrega-Torrus M, Ferrández-Roldán A,
#' Roncalli V, Navratilova P, Thompson EM, Onuma T, Nishida H, Cañestro C,
#' Luscombe NM (2024). Extreme genome scrambling in marine planktonic
#' _Oikopleura dioica_ cryptic species. *Genome Research*, 34(3), 426–440.
#' \url{https://doi.org/10.1101/gr.278295.123}. PMID: 38621828
#'
#' Bridge regions have also been called \dQuote{simultaneous gaps} in the
#' comparison of the mouse and human genomes by Kent WJ, Baertsch R, Hinrichs
#' A, Miller W, Haussler D. (_Evolution's cauldron: duplication, deletion, and
#' rearrangement in the mouse and human genomes._ Proc Natl Acad Sci U S A.
#' 2003;100(20):11484-11489. doi:10.1073/pnas.1932072100)
#'
#' @param gb A [`GBreaks`] object.
#'
#' @return Returns a new `GBreaks` object of shorter length.  Its length will
#' be zero if no bridge regions were found.
#'
#' @family Colinearity functions
#' @family modifier functions
#'
#' @author Charles Plessy
#'
#' @examples
#' exampleColinear5
#' bridgeRegions(exampleColinear5)
#'
#' # Note the zero-width ranges when aligned regions are directly adjacent.
#' exampleColinear3
#' bridgeRegions(exampleColinear3)
#'
#' @export

bridgeRegions <- function(gb) {
  gb <- sort(gb, ignore.strand = TRUE)
  # The ranges that are colinear with the next one (see windowPatterns.R)
  i <- which(colinearWithNext(gb))
  # The bases between the two ranges of each colinear pair, on each genome, as
  # a range of width zero when they are adjacent: the same junctions as the
  # breakpoint regions of findSVs().
  target <- unstrand(granges(gb))
  query  <- unstrand(granges(gb$query))
  GBreaks(target = pgap(target[i], target[i + 1L]),
          query  = pgap(query[i],  query[i + 1L]))
}
