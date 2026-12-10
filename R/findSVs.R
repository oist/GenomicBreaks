#' Find structural variants
#'
#' Finds the structural variants that explain the arrangement of the aligned
#' ranges of a [`GBreaks`] object, and reports each of them as an _event_: one
#' range that covers the rearranged ranges on each genome, with the regions
#' where its breakpoints can be.
#'
#' @details `findSVs()` examines windows of consecutive ranges on the _target_
#' genome.  A window starts and ends with a _flank_, `X` and `Y`; the ranges
#' between the flanks are the _rearranged_ ranges, called `A`, `B`, `C`... in
#' _target_ order.  The window is named after the order of its ranges on the
#' _query_ genome, read in the direction of the flanks, with each range in upper
#' case when it has the same orientation as the flanks and in lower case
#' otherwise.  For instance, `X a Y` is an inversion: `A` is between `X` and
#' `Y` on both genomes, in the opposite orientation.
#'
#' The `name` of an event is its type followed by the letters of its rearranged
#' ranges, and the strand of the event is the strand of its flanks:
#'
#' - `Inv`: inversion of one range, `Inv a` (see [`flagInversions()`]).
#' - `Twi`: twin inversions, two inverted neighbours that share a breakpoint,
#'   `Twi a b` (see [`flagTwinInversions()`]).
#' - `Dbl`: two overlapping inversions, `Dbl b c A` or `Dbl C a b` (see
#'   [`flagDoubleInversions()`]).
#' - `Tpl`: three overlapping inversions, in 26 arrangements (see
#'   [`flagTripleInversions()`]).
#' - `Tra`: transposition of one range, `Tra A`, or `Tra a` when the moved
#'   range is also inverted (see [`flagTranslocations()`]).  When a range is
#'   moved over a single range (_target_ `X A B Y`, _query_ `X B A Y`), either
#'   of them can be seen as moved: the event covers both, and is named
#'   `Tra B A`.  When the flanks of the two places where the moved range is
#'   seen are on opposite strands, its orientation relative to its flanks is
#'   undetermined: the event is on the `*` strand, and its name is `NA`.
#'
#' The flag functions name the windows differently, with the letters in upper
#' case when the range is on the plus strand of the _query_ genome: the event
#' `Inv a` on the minus strand is the window `y A x` of the flag functions.
#'
#' `removeSVs()` removes the rearranged ranges of events found by `findSVs()`,
#' and coalesces the ranges that become colinear, which can reveal larger
#' rearrangements.  `iterateSVs()` coalesces `gb`, then alternates `findSVs()`
#' and `removeSVs()` until no event is found.  The events of a later iteration
#' can contain those of earlier ones.
#'
#' @section Breakpoint regions:
#' Each junction between two ranges of an event that are neighbours on one
#' genome is a breakpoint.  The DNA breakpoint is in the bases between the two
#' ranges, which [`GenomicRanges::pgap()`] computes, as a range of width zero
#' when the two ranges are adjacent.  The `tbreaks` and `qbreaks` columns hold
#' these regions on the _target_ and the _query_ genomes, sorted along each
#' genome:
#'
#' - For the inversions and the swaps of two neighbours, they go from the
#'   junction with `X` to the junction with `Y`.  Their `range()` is the region
#'   from just after `X` to just before `Y`.
#' - For the other transpositions, they are the junctions of the _payload
#'   region_ (`U|A` and `A|V` on the _target_ genome, `U|V` on the _query_
#'   genome) and of the _site_ (`X|Y` on the _target_ genome, `X|A` and `A|Y`
#'   on the _query_ genome), when seen (see [`flagTranslocations()`]).
#'
#' With `iterateSVs()`, the breakpoint regions of the events found after the
#' first iteration are computed once the earlier events are removed, and can
#' contain their ranges.
#'
#' @section Limitations:
#' - Colinear neighbours hide the arrangements that they are part of: coalesce
#'   them first with [`coalesce_contigs()`], as `iterateSVs()` does.
#' - Inversions next to the end of a sequence are not found, as one of their
#'   flanks is missing.
#' - The events found in one call can overlap.  `removeSVs()` removes all their
#'   rearranged ranges.
#'
#' @section Unstranded ranges (experimental):
#' Inversions never involve ranges on the `*` strand.  Transpositions can (see
#' [`flagTranslocations()`]); when the moved range or its flanks are on the `*`
#' strand, the name of the event is `NA`, as the orientation of the moved range
#' relative to its flanks is unknown.  This behaviour may change in future
#' versions.
#'
#' @param gb A [`GBreaks`] object, sorted (see [`isSorted()`]) except for
#'        `iterateSVs()`.
#' @param tol Ranges separated by more than `tol` unaligned bases on either
#'        genome are not considered adjacent (see [`flagInversions()`] and
#'        [`flagTranslocations()`]).  `removeSVs()` and `iterateSVs()` also
#'        pass it to [`coalesce_contigs()`].
#' @param sv The events found in `gb` by `findSVs()`.
#' @param maxIterations Maximal number of iterations.  A warning is issued when
#'        more events remain to be found after the last one.
#'
#' @return `findSVs()` returns a `GBreaks` object with one range per event.  Its
#' _target_ range and its `query` range cover the rearranged ranges of the
#' event (for a transposition, the moved range), and its strand is the strand
#' of the flanks.  Metadata columns:
#'
#' - `type`: factor, with the levels `Inv`, `Tra`, `Twi`, `Dbl` and `Tpl`;
#' - `name`: character (see Details);
#' - `tbreaks`, `qbreaks`: [`GenomicRanges::GRangesList`] objects of the
#'   breakpoint regions on each genome (see the section _Breakpoint regions_);
#' - `index`: an [`IRanges::IRanges`] object of the positions of the
#'   rearranged ranges in `gb`.
#'
#' The events are ordered by the position of their first rearranged range.
#'
#' `removeSVs()` returns `gb` without the rearranged ranges of the events,
#' coalesced.
#'
#' `iterateSVs()` returns the events of all iterations, in the order in which
#' they were found, with an `iteration` column instead of `index`, and the
#' object that remains after the last iteration in `metadata(x)$remaining`.
#'
#' @author Claude Opus 5.5 (Anthropic), prompted by Charles Plessy
#'
#' @family Structural variants
#'
#' @examples
#' findSVs(exampleInversion)
#' # The same, with the flanks on the minus strand of the query genome
#' findSVs(reverse(exampleInversion, query = TRUE))
#' findSVs(exampleDoubleInversion1)
#' findSVs(exampleTranslocation)
#' # A range moved along one sequence (target: X Y U A V; query: X A Y U V)
#' findSVs(permutationVectorToGBreaks(c(1, 3, 4, 2, 5)))
#' # Coalescing Y and U leaves A and the merged range exchanged.
#' findSVs(coalesce_contigs(permutationVectorToGBreaks(c(1, 3, 4, 2, 5))))
#'
#' # Breakpoint regions
#' sv <- findSVs(exampleInversion)
#' sv$tbreaks
#' range(sv$tbreaks)
#'
#' # Nested inversions are found one after the other.
#' sv <- findSVs(exampleNestedInversions)
#' removeSVs(exampleNestedInversions, sv)
#' iterateSVs(exampleNestedInversions)
#'
#' @importFrom S4Vectors decode metadata metadata<- splitAsList
#' @importFrom methods as
#' @export

findSVs <- function(gb, tol = Inf) {
  if (length(gb) >= 2 && isFALSE(isSorted(gb)))
    stop("Can not run on non-sorted objects.")
  events <- rbind(windowEvents(gb, tol), transpositionEvents(gb, tol))
  events$type <- factor(events$type, levels = c("Inv", "Tra", "Twi", "Dbl", "Tpl"))
  events <- events[order(events$first, events$last, events$type), ]
  target <- unstrand(granges(gb))
  query  <- unstrand(granges(gb$query))
  rearranged <- IRanges(events$first, events$last)
  # The rearranged ranges of an event are on one sequence of each genome.
  span <- function(r) {
    spans <- range(extractList(r, rearranged))
    stopifnot(all(lengths(spans) == 1L))
    unlist(spans, use.names = FALSE)
  }
  # The bases between two ranges, whatever their order, as a range of width
  # zero when they are adjacent (or overlap).
  breaks <- function(r, from, to) relist(pgap(r[unlist(from)], r[unlist(to)]), from)
  sv <- GBreaks(target = span(target), query = span(query), strand = events$strand)
  sv$type    <- events$type
  sv$name    <- events$name
  sv$tbreaks <- breaks(target, events$tfrom, events$tto)
  sv$qbreaks <- breaks(query,  events$qfrom, events$qto)
  sv$index   <- rearranged
  sv
}

#' @rdname findSVs
#' @export

removeSVs <- function(gb, sv, tol = Inf) {
  if (is.null(sv$index))
    stop("'sv' has no 'index' column: give the result of findSVs(gb).")
  rearranged <- unlist(as(sv$index, "IntegerList"), use.names = FALSE)
  if (length(rearranged) &&
      (max(rearranged) > length(gb) || ! identical(start(sv), start(gb)[start(sv$index)])))
    stop("'sv' does not match 'gb': give the result of findSVs(gb).")
  coalesce_contigs(gb[! seq_along(gb) %in% rearranged], tol = tol)
}

#' @rdname findSVs
#' @export

iterateSVs <- function(gb, tol = Inf, maxIterations = 10) {
  gb <- coalesce_contigs(gb, tol = tol)
  found <- list()
  sv <- findSVs(gb, tol)
  while (length(sv) > 0 && length(found) < maxIterations) {
    sv$iteration <- length(found) + 1L
    found <- c(found, list(sv))
    gb <- removeSVs(gb, sv, tol)
    sv <- findSVs(gb, tol)
  }
  if (length(sv) > 0)
    warning("More structural variants remain after ", maxIterations, " iterations.")
  if (length(found) > 0) {
    sv <- do.call(c, found)
  } else {
    sv <- sv[0]
    sv$iteration <- integer(0)
  }
  sv$index <- NULL
  metadata(sv)$remaining <- gb
  sv
}

# How findSVs() works (internal functions)
#
# Each kind of event is described by a DataFrame with one row per event:
#  - first, last: the positions of its rearranged ranges in `gb`;
#  - strand: the strand of its flanks;
#  - type, name: see the help page;
#  - tfrom, tto: the positions of the two ranges of each of its junctions on
#    the target genome (IntegerList: one vector per event);
#  - qfrom, qto: the same on the query genome.
# findSVs() binds these tables and computes the ranges of the events and their
# breakpoint regions.

eventTable <- function(first = integer(0), last = integer(0), strand = character(0),
                       type = character(0), name = character(0),
                       tfrom = IntegerList(), tto = IntegerList(),
                       qfrom = IntegerList(), qto = IntegerList()) {
  DataFrame(first = first, last = last, strand = strand, type = type, name = name,
            tfrom = unname(tfrom), tto = unname(tto), qfrom = unname(qfrom), qto = unname(qto))
}

# The names of the windows of the tables of inversions, in both readings: one
# row per reading, with the name of the window as computed by
# windowArrangements() (`arrangement`), its width, the type and the name of
# the event, and the strand of the flanks.  The name of the event is the same
# in both readings.

structuralVariantArrangements <- function() {
  tables <- list(Inv = inversionArrangements,
                 Twi = twinInversionArrangements,
                 Dbl = doubleInversionArrangements,
                 Tpl = tripleInversionArrangements)
  v     <- unlist(unname(tables), recursive = FALSE)
  type  <- rep(names(tables), lengths(tables))
  plus  <- vapply(v, arrangementName, "", USE.NAMES = FALSE)
  minus <- vapply(lapply(v, otherStrandArrangement), arrangementName, "", USE.NAMES = FALSE)
  central <- sub("^X (.*) Y$", "\\1", plus)  # The names without the flanks
  DataFrame(arrangement = c(plus, minus),
            width       = rep(lengths(v, use.names = FALSE), 2),
            type        = rep(type, 2),
            name        = rep(paste(type, central), 2),
            strand      = rep(c("+", "-"), each = length(v)))
}

# Events of the windows of consecutive ranges whose names are in the tables of
# inversions.  The junctions are between consecutive ranges of the window in
# target order and in query order.

windowEvents <- function(gb, tol) {
  arr    <- structuralVariantArrangements()
  widths <- sort(unique(arr$width))
  if (length(gb) < min(widths)) return(eventTable())
  # The names of the windows of all widths, in one pass
  windows <- windowArrangements(gb, widths, tol)
  hits <- do.call(rbind, lapply(seq_along(widths), \(k) {
    i <- which(windows[[k]] %in% arr$arrangement)
    DataFrame(start = i, width = rep(widths[k], length(i)), arrangement = windows[[k]][i])
  }))
  m <- match(hits$arrangement, arr$arrangement)
  # Positions of the ranges of each window, in target order and in query order
  inTarget <- as(IRanges(hits$start, width = hits$width), "IntegerList")
  qrank    <- rank(unstrand(zeroWidthAsPoints(gb$query)), ties.method = "first")
  inQuery  <- inTarget[order(relist(qrank[unlist(inTarget)], inTarget))]
  eventTable(first  = hits$start + 1L,
             last   = hits$start + hits$width - 2L,
             strand = arr$strand[m],
             type   = arr$type[m],
             name   = arr$name[m],
             tfrom  = heads(inTarget, -1L), tto = tails(inTarget, -1L),
             qfrom  = heads(inQuery,  -1L), qto = tails(inQuery,  -1L))
}

# Events of the transpositions found by flagTranslocations(): one per moved
# range `A`, seen at its payload region `U A V`, at its site `X Y`, or at both.
# Target: X Y . . . U A V  (junctions U|A, A|V and X|Y)
# Query:  X A Y . . . U V  (junctions U|V, X|A and A|Y)
# When Y . . . U is one range, as after coalescing, either A or that range can
# be seen as moved over the other: both are found, with the same junctions.
# These swaps of two neighbours (target X A B Y, query X B A Y) are one event.

transpositionEvents <- function(gb, tol) {
  if (length(gb) < 3) return(eventTable())
  tr <- flagTranslocations(gb, tol = tol, details = TRUE)
  U <- which(!is.na(tr$traPayload))
  X <- which(!is.na(tr$trsPayload))
  A <- sort(unique(c(tr$traPayload[U], tr$trsPayload[X])))  # The moved ranges
  if (length(A) == 0) return(eventTable())
  u <- U[match(A, tr$traPayload[U])]  # NA when the payload region is not seen
  x <- X[match(A, tr$trsPayload[X])]  # NA when the site is not seen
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
  event   <- cumsum(! c(FALSE, head(swap, -1)))  # The event of each moved range
  nEvents <- max(event)
  # The junctions of each event, without duplicates, sorted along the genome
  # by `key`.
  junctions <- function(e, i, j, key) {
    from <- pmin(i, j)
    to   <- pmax(i, j)
    keep <- ! duplicated(cbind(e, from, to))
    o    <- order(e[keep], key[keep])
    f    <- factor(e[keep][o], levels = seq_len(nEvents))
    list(from = splitAsList(from[keep][o], f), to = splitAsList(to[keep][o], f))
  }
  pu <- !is.na(u)
  px <- !is.na(x)
  ti <- c(u[pu], A[pu], x[px])
  tj <- c(A[pu], u[pu] + 2L, x[px] + 1L)
  qi <- c(u[pu], x[px], A[px])
  qj <- c(u[pu] + 2L, A[px], x[px] + 1L)
  qrank <- rank(unstrand(zeroWidthAsPoints(gb$query)), ties.method = "first")
  tJunctions <- junctions(event[c(which(pu), which(pu), which(px))], ti, tj, pmin(ti, tj))
  qJunctions <- junctions(event[c(which(pu), which(px), which(px))], qi, qj,
                          pmin(qrank[qi], qrank[qj]))
  # The strand of the flanks: flagTranslocations() requires the two flanks of
  # a payload region, and the two of a site, to be on the same strand.  When
  # the flanks of the payload region and of the site are on opposite strands,
  # the orientation of the moved range relative to its flanks is undetermined.
  sPayload <- st[u]
  sSite    <- st[x]
  flanks   <- ifelse(is.na(u), sSite, ifelse(is.na(x) | sPayload == sSite, sPayload, "*"))
  # Events are described by their first moved range.
  first  <- A[! duplicated(event)]
  last   <- A[! duplicated(event, fromLast = TRUE)]
  flanks <- flanks[! duplicated(event)]
  moved  <- st[first]
  name   <- ifelse(first != last, "Tra B A",
                   ifelse(flanks == "*" | moved == "*", NA_character_,
                          ifelse(flanks == moved, "Tra A", "Tra a")))
  eventTable(first = first, last = last, strand = flanks, type = rep("Tra", nEvents),
             name = as.character(name),
             tfrom = tJunctions$from, tto = tJunctions$to,
             qfrom = qJunctions$from, qto = qJunctions$to)
}
