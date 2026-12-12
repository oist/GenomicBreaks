# Simulations stored in the package (see ?simulateRearrangements), rebuilt as
# GBreaks objects.
loadSimulations <- function(n = Inf) {
  f <- system.file("extdata/simulatedRearrangements.rds", package = "GenomicBreaks")
  # Fallback when the tests are run on sourced files, without the package
  if (f == "") f <- test_path("../../inst/extdata/simulatedRearrangements.rds")
  sims <- readRDS(f)
  sims <- head(sims, n)
  lapply(sims, \(s) permutationVectorToGBreaks(s$v, s$tsplit, s$qsplit))
}

# Brute-force implementation of the definitions of the payload regions and
# sites of transpositions (see transpositionPlaces()), for a sorted object.
# Returns two logical vectors: `tra`, true on the U of each payload region, and
# `trs`, true on the X of each site.
#  - tra: U A V consecutive on one target sequence, U and V on the same
#    strand, and V immediately after U on the query, in the direction of the
#    strand.
#  - trs: X Y consecutive on one target sequence and on the same strand, with
#    exactly one range between them on the query, in the direction of the
#    strand.
#  Unstranded ranges are tested in both directions.
bruteTranslocations <- function(gb) {
  n  <- length(gb)
  ts <- as.character(seqnames(gb))
  qs <- as.character(seqnames(gb$query))
  st <- as.character(strand(gb))
  qrank <- ave(start(gb$query), qs, FUN = rank)
  steps <- lapply(st, \(s) switch(s, "+" = 1, "-" = -1, "*" = c(-1, 1)))
  tra <- trs <- logical(n)
  for (i in seq_len(n)) {
    if (i + 2 <= n) {
      U <- i; V <- i + 2
      if (ts[U] == ts[V] && st[U] == st[V] && qs[U] == qs[V] &&
          any(qrank[V] == qrank[U] + steps[[U]])) tra[U] <- TRUE
    }
    if (i + 1 <= n) {
      X <- i; Y <- i + 1
      if (ts[X] == ts[Y] && st[X] == st[Y] && qs[X] == qs[Y] &&
          any(qrank[Y] == qrank[X] + 2 * steps[[X]])) trs[X] <- TRUE
    }
  }
  list(tra = tra, trs = trs)
}

# Brute-force implementation of the definition of windowPatterns(), for a
# sorted object whose query ranges do not overlap.  The window of w ranges
# starting at range i has a name when its ranges are consecutive on one target
# sequence, are on the plus or minus strand, and are consecutive on one query
# sequence, with no other range between them, all gaps being at most tol on
# both genomes.  Its name is that of its permutation vector (see
# permutationVector()): the query ranks of its ranges, signed by strand.  This
# uses the order of the query ranges, not precede() or the look-ahead values.
# With ignore.strand = TRUE, all ranges are read as if on the plus strand.
bruteWindowNames <- function(gb, w, tol = Inf, ignore.strand = FALSE) {
  n   <- length(gb)
  out <- rep(NA_character_, n)
  if (n < w) return(out)
  ts <- as.character(seqnames(gb))
  st <- if (ignore.strand) rep("+", n) else as.character(strand(gb))
  q  <- gb$query
  qs <- as.character(seqnames(q))
  byQuery <- order(qs, start(q), end(q))
  qrank <- integer(n)
  qrank[byQuery] <- seq_len(n)
  # Gaps to the next range on the target, and to the range of next rank on
  # the query (NA between sequences)
  tgap <- c(distance(granges(gb)[-n], granges(gb)[-1], ignore.strand = TRUE), NA)
  qgapAfterRank <- c(distance(q[byQuery[-n]], q[byQuery[-1]], ignore.strand = TRUE), NA)
  for (i in seq_len(n - w + 1)) {
    idx <- i + seq_len(w) - 1
    r   <- qrank[idx]
    if (any(ts[idx] != ts[i]) || any(qs[idx] != qs[i]) || any(st[idx] == "*")) next
    # No other range between them on the query
    if (max(r) - min(r) != w - 1) next
    if (!isTRUE(all(tgap[idx[-w]] <= tol)) ||
        !isTRUE(all(qgapAfterRank[min(r) + seq_len(w - 1) - 1] <= tol))) next
    out[i] <- patternName((r - min(r) + 1) * ifelse(st[idx] == "+", 1, -1))
  }
  out
}

# Brute-force implementation of the definition of coalesce_contigs(), for an
# object where all ranges are stranded, or all are on the `*` strand.  Two
# consecutive ranges are colinear when their window reads "X Y" or "y x" (see
# bruteWindowNames()), or, when all ranges are on the `*` strand, "X Y" or
# "Y X".  Each run of colinear ranges becomes one range on each genome, from
# the smallest start to the largest end of its ranges.
bruteCoalesce <- function(gb, tol = Inf) {
  gb <- sort(gb, ignore.strand = TRUE)
  unstranded <- all(as.character(strand(gb)) == "*")
  pairs <- bruteWindowNames(gb, 2, tol, ignore.strand = unstranded)
  colinear <- pairs %in% (if (unstranded) c("X Y", "Y X") else c("X Y", "y x"))
  run   <- cumsum(c(TRUE, !head(colinear, -1)))
  first <- !duplicated(run)
  q <- gb$query
  target <- GRanges(seqnames(gb)[first],
                    IRanges(as.vector(tapply(start(gb), run, min)), as.vector(tapply(end(gb), run, max))),
                    strand = strand(gb)[first], seqinfo = seqinfo(gb))
  query  <- GRanges(seqnames(q)[first],
                    IRanges(as.vector(tapply(start(q), run, min)), as.vector(tapply(end(q), run, max))),
                    seqinfo = seqinfo(q))
  out <- GBreaks(target = target, query = query)
  score(out) <- width(out)
  sort(out, ignore.strand = TRUE)
}

# One object in which the patterns follow each other along both genomes:
# the k-th pattern uses the blocks following those of the previous ones,
# so that windows also cross from one pattern to the next.
concatenatePatterns <- function(patterns) {
  offsets <- cumsum(c(0, head(lengths(patterns), -1)))
  permutationVectorToGBreaks(unlist(mapply(\(v, o) sign(v) * (abs(v) + o),
                                           patterns, offsets, SIMPLIFY = FALSE)))
}

# Combine objects into one, each on target and query sequences of its own, so
# that a function can be run once on all of them.
combineObjects <- function(objects) {
  pieces <- lapply(seq_along(objects), \(k) {
    gb <- objects[[k]]
    GBreaks(target = GRanges(paste0("o", k, "_", seqnames(gb)), ranges(gb), strand = strand(gb)),
            query  = GRanges(paste0("o", k, "_", seqnames(gb$query)), ranges(gb$query),
                             strand = strand(gb$query)))
  })
  # The pieces share no sequence, which is the point: do not warn about it.
  suppressWarnings(do.call(c, pieces))
}

# Give random strands to the query ranges, which the flag functions ignore:
# the orientation of an alignment is the strand of its target range.
randomQueryStrands <- function(gb) {
  q <- gb$query
  strand(q) <- sample(c("+", "-"), length(q), replace = TRUE)
  gb$query <- q
  gb
}

# All signed permutation vectors of length n.
allSignedPermutations <- function(n) {
  p <- as.matrix(expand.grid(rep(list(seq_len(n)), n)))
  p <- p[apply(p, 1, \(r) length(unique(r)) == n), , drop = FALSE]
  s <- as.matrix(expand.grid(rep(list(c(-1, 1)), n)))
  unlist(lapply(seq_len(nrow(p)), \(i) lapply(seq_len(nrow(s)), \(j) unname(p[i, ] * s[j, ]))),
         recursive = FALSE)
}

# Shorten each range by 0 to `max` bases on each genome, so that the gaps
# between blocks built by permutationVectorToGBreaks() vary.
jitterGaps <- function(gb, max = 20) {
  n <- length(gb)
  ranges(gb) <- IRanges(start(gb), width = width(gb) - sample(0:max, n, TRUE))
  gb$query   <- GRanges(seqnames(gb$query),
                        IRanges(start(gb$query), width = width(gb$query) - sample(0:max, n, TRUE)),
                        seqinfo = seqinfo(gb$query))
  gb
}

# Move the first or the last range of a GBreaks object to a new target
# sequence, ordered before or after the existing ones so that the object stays
# sorted.  The query ranges are unchanged.
moveToOtherTargetSeq <- function(gb, i) {
  stopifnot(i %in% c(1, length(gb)))
  if (i == 1) {
    seqlevels(gb) <- c("chr0", seqlevels(gb))
    seqnames(gb)[i] <- "chr0"
  } else {
    seqlevels(gb) <- c(seqlevels(gb), "chrZ")
    seqnames(gb)[i] <- "chrZ"
  }
  gb
}

# Remove the orientation of all ranges, as in objects made from unoriented
# reciprocal best hits.
unstrand <- function(gb) {
  strand(gb) <- "*"
  gb
}

# Add the bridge regions (unstranded "mapped regions" between colinear
# alignments) to a GBreaks object.
withBridges <- function(gb) {
  br <- bridgeRegions(gb)
  out <- c(granges(gb), granges(br))
  out$query <- c(gb$query, br$query)
  sort(GBreaks(out), ignore.strand = TRUE)
}

# Make the blocks of an object built by permutationVectorToGBreaks() (with the
# default spacing of 100) adjacent on both genomes, so that its bridge regions
# have a width of zero.
adjacent <- function(gb) {
  ranges(gb) <- IRanges(start(gb), width = 100)
  gb$query   <- GRanges(seqnames(gb$query), IRanges(start(gb$query), width = 100),
                        seqinfo = seqinfo(gb$query))
  gb
}

# Same as withBridges(), but the bridge regions carry the strand of their
# flanks, as in wholeGenomeClassification().
withStrandedBridges <- function(gb) {
  x  <- withBridges(gb)
  st <- as.character(strand(x))
  for (i in which(st == "*")) st[i] <- st[i - 1]
  strand(x) <- st
  x
}

# Brute-force definitions for findSVs().  The bases between two ranges on one
# sequence, whatever their order: a range of width zero when they are
# adjacent.  The ranges must not overlap.  The ranges are given as rows of a
# data frame (see asTable()), or as two GRanges objects of length one.
asTable <- function(r) data.frame(seq = as.character(seqnames(r)), start = start(r), end = end(r))
bruteGapRows <- function(df, i, j) {
  stopifnot(df$seq[i] == df$seq[j])
  if (df$start[j] < df$start[i]) { tmp <- i; i <- j; j <- tmp }
  stopifnot(df$end[i] < df$start[j])
  # Integer arithmetic: paste0() writes the number 500000 as "5e+05".
  paste0(df$seq[i], ":", df$end[i] + 1L, "-", df$start[j] - 1L)
}
bruteGap <- function(a, b) bruteGapRows(rbind(asTable(a), asTable(b)), 1, 2)

# The gaps between the consecutive ranges of `r` listed in `idx`.
bruteJunctions <- function(r, idx) {
  df <- asTable(r)
  vapply(seq_len(length(idx) - 1), \(k) bruteGapRows(df, idx[k], idx[k + 1]), "")
}

# The structural variant of the window of `w` ranges of `gb` that starts at
# range `i`: the
# span of its central ranges on each genome, the gaps between consecutive
# ranges in target order and in query order, and the region from just after
# X to just before Y on each genome.
bruteWindowSV <- function(gb, i, w) {
  idx     <- i:(i + w - 1)
  central <- idx[-c(1, w)]
  t       <- asTable(gb)
  q       <- asTable(gb$query)
  byQuery <- idx[order(q$start[idx])]
  span    <- function(df) paste0(df$seq[central[1]], ":", min(df$start[central]),
                                 "-", max(df$end[central]))
  gaps    <- function(df, idx) vapply(seq_len(length(idx) - 1),
                                      \(k) bruteGapRows(df, idx[k], idx[k + 1]), "")
  list(target  = span(t), query = span(q),
       tbreaks = gaps(t, idx), qbreaks = gaps(q, byQuery),
       tregion = bruteGapRows(t, idx[1], idx[w]),
       qregion = bruteGapRows(q, byQuery[1], byQuery[w]))
}

# Chains of junctions of a window given as a permutation vector (see
# permutationVector()): an independent derivation of the simple inversions of
# the patterns, from the theory of the breakpoint graph, where these chains
# are its cycles.  Range i has two ends, 2i - 1 (its start) and 2i (its end),
# in target orientation.  Junction j of the target genome joins the end of
# range j to the start of range j + 1; junction j of the query genome joins
# the facing ends of the j-th and (j + 1)-th ranges in query order.  A chain
# goes from a range end to the other end of its target junction, then to the
# other end of its query junction, and so on, until it closes.  Returns one
# element per chain, with the junctions of the target genome (`t`) and of the
# query genome (`q`) that it holds.
bruteCycles <- function(v) {
  w <- length(v)
  o <- order(abs(v))                             # Ranges in query order
  left  <- ifelse(v[o] > 0, 2L * o - 1L, 2L * o) # Their left and right ends
  right <- ifelse(v[o] > 0, 2L * o, 2L * o - 1L)
  tPartner <- tJunction <- qPartner <- qJunction <- rep(NA_integer_, 2L * w)
  for (j in seq_len(w - 1)) {
    a <- 2L * j
    b <- 2L * j + 1L
    tPartner[c(a, b)] <- c(b, a)
    tJunction[c(a, b)] <- j
    a <- right[j]
    b <- left[j + 1]
    qPartner[c(a, b)] <- c(b, a)
    qJunction[c(a, b)] <- j
  }
  seen <- rep(FALSE, w - 1)
  cycles <- list()
  for (j in seq_len(w - 1)) {
    if (seen[j]) next
    t <- q <- integer(0)
    e <- 2L * j
    repeat {
      t <- c(t, tJunction[e])
      seen[tJunction[e]] <- TRUE
      e <- tPartner[e]
      q <- c(q, qJunction[e])
      e <- qPartner[e]
      if (tJunction[e] %in% t) break
    }
    cycles[[length(cycles) + 1]] <- list(t = sort(t), q = sort(q))
  }
  cycles
}

# Apply inversions to the target arrangement of a window of w ranges.  Each
# inversion is given by the two junctions of the target genome that it cuts
# (see bruteCycles()); it inverts what lies between them in the arrangement
# reached so far.  Returns the arrangement in query order (signed positions
# in the target genome), or NULL when a junction is no longer there.
replayInversions <- function(w, cuts) {
  s <- seq_len(w)
  for (junctions in cuts) {
    left  <- ifelse(s > 0, 2L * abs(s) - 1L, 2L * abs(s))
    right <- ifelse(s > 0, 2L * abs(s), 2L * abs(s) - 1L)
    at <- vapply(junctions, \(j) {
      k <- which((right[-w] == 2L * j & left[-1] == 2L * j + 1L) |
                 (right[-w] == 2L * j + 1L & left[-1] == 2L * j))
      if (length(k) == 1) k else NA_integer_
    }, 1L)
    if (anyNA(at)) return(NULL)
    i <- min(at) + 1L
    j <- max(at)
    s[i:j] <- -rev(s[i:j])
  }
  s
}

# All the orders of the elements of x
allOrders <- function(x) {
  if (length(x) <= 1) return(list(x))
  unlist(lapply(seq_along(x), \(i) lapply(allOrders(x[-i]), \(o) c(x[i], o))), recursive = FALSE)
}

# Brute-force implementation of the definition of findWindows(), for a sorted
# object whose query ranges do not overlap.  A window of w ranges is reported
# when its ranges are on one sequence of each genome and on the plus or minus
# strand, are consecutive on the query genome too, have their flanks first and
# last on both genomes and on the same strand, hold no colinear neighbours,
# and contain no smaller window with these properties.  Returns the position
# of the left flank, the width, the pattern read in the direction of the
# flanks, and the strand of the flanks.
bruteWindows <- function(gb, maxCentral = 8) {
  n  <- length(gb)
  ts <- as.character(seqnames(gb))
  qs <- as.character(seqnames(gb$query))
  st <- as.character(strand(gb))
  # Rank of each range along the query genome, all sequences together
  qrank <- integer(n)
  qrank[order(qs, start(gb$query))] <- seq_len(n)
  # Is range i colinear with range i + 1?
  colinear <- function(i)
    ts[i] == ts[i + 1] && qs[i] == qs[i + 1] && st[i] == st[i + 1] &&
      ((st[i] == "+" && qrank[i + 1] == qrank[i] + 1) || (st[i] == "-" && qrank[i + 1] == qrank[i] - 1))
  out <- data.frame(start = integer(0), width = integer(0), pattern = character(0), strand = character(0))
  for (w in seq_len(maxCentral) + 2) for (i in seq_len(max(0, n - w + 1))) {
    idx <- i:(i + w - 1)
    if (length(unique(ts[idx])) > 1 || length(unique(qs[idx])) > 1 || any(st[idx] == "*")) next
    if (max(qrank[idx]) - min(qrank[idx]) != w - 1) next   # One block on the query genome
    byQuery <- idx[order(qrank[idx])]
    plus  <- st[i] == "+" && st[i + w - 1] == "+" && byQuery[1] == i         && byQuery[w] == i + w - 1
    minus <- st[i] == "-" && st[i + w - 1] == "-" && byQuery[1] == i + w - 1 && byQuery[w] == i
    if (!plus && !minus) next
    if (any(vapply(idx[-w], colinear, TRUE))) next
    # The ranges in query order, read in the direction of the flanks
    rangeNames <- c("X", LETTERS[seq_len(w - 2)], "Y")
    ord     <- if (plus) byQuery else rev(byQuery)
    letters <- rangeNames[ord - i + 1]
    pattern <- paste(ifelse(st[ord] == st[i], letters, tolower(letters)), collapse = " ")
    out <- rbind(out, data.frame(start = i, width = w, pattern = pattern, strand = st[i]))
  }
  minimal <- vapply(seq_len(nrow(out)), \(k)
    !any(out$width < out$width[k] & out$start >= out$start[k] &
         out$start + out$width <= out$start[k] + out$width[k]), TRUE)
  out <- out[minimal, ]
  out[order(out$start), ]
}

# Permutation vector of a pattern such as "X b c A Y", and the pattern of the
# same window when the genomes are swapped: the inverse signed permutation.
# When the flanks are on the minus strand, the two genomes run in opposite
# directions along the window, and the pattern is read in the direction of the
# flanks on the query genome: in the swapped object, the window is read from
# its other end, which gives the mirror image of the inverse permutation.
patternVector <- function(pattern) {
  ranges <- strsplit(pattern, " ")[[1]]
  w <- length(ranges)
  v <- integer(w)
  v[match(toupper(ranges), c("X", LETTERS[seq_len(w - 2)], "Y"))] <-
    ifelse(ranges == toupper(ranges), 1L, -1L) * seq_len(w)
  v
}
swappedPattern <- function(pattern, strand) mapply(\(p, s) {
  v <- patternVector(p)
  u <- integer(length(v))
  u[abs(v)] <- sign(v) * seq_along(v)
  if (s == "-") u <- rev(sign(u) * (length(u) + 1L - abs(u)))
  patternName(u)
}, pattern, as.character(strand), USE.NAMES = FALSE)

# Brute-force implementation of the definition of keepLinked(), for an object
# in which no two ranges of a sequence start at the same position.  It returns
# the positions of the alignments that are kept.  Every pair of alignments of
# a target sequence is tested, the alignments between two alignments are
# counted for each pair, and the groups are made by merging the groups of two
# linked alignments, one pair at a time.
bruteLinked <- function(gb, count = 3, distance = 1e6, tween = 5) {
  tg <- asTable(granges(gb))
  qr <- asTable(gb$query)
  # Bases between two ranges of the same sequence, zero when they overlap.
  gap     <- function(x, i, j)
    max(0, max(x$start[i], x$start[j]) - min(x$end[i], x$end[j]) - 1)
  # Other ranges of the same sequence that start between the two ranges.
  starts  <- function(x) split(x$start, x$seq)
  between <- function(x, starts, i, j) {
    onSeq <- starts[[x$seq[i]]]
    sum(onSeq > min(x$start[i], x$start[j]) & onSeq < max(x$start[i], x$start[j]))
  }
  tstarts <- starts(tg)
  qstarts <- starts(qr)
  group   <- seq_along(gb)
  for (onTarget in split(seq_along(gb), tg$seq))
    for (i in onTarget) for (j in onTarget)
      if (i < j && qr$seq[i] == qr$seq[j] &&
          gap(tg, i, j) <= distance && gap(qr, i, j) <= distance &&
          between(tg, tstarts, i, j) <= tween && between(qr, qstarts, i, j) <= tween)
        group[group == group[j]] <- group[i]
  half <- function(gr) {
    covered <- tapply(width(gr), group, sum)[as.character(group)]
    len     <- seqlengths(gr)[as.character(seqnames(gr))]
    ! is.na(len) & covered >= len / 2
  }
  which(unname(table(group)[as.character(group)] >= count | half(granges(gb)) | half(gb$query)))
}
