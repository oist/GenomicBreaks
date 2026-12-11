# Checks on a real alignment of two genomes.  The package ships none, so these
# tests are skipped unless the environment variable GENOMICBREAKS_TEST_MAF
# gives the path of a one-to-one alignment that load_genomic_breaks() reads:
#
#   GENOMICBREAKS_TEST_MAF=/path/to/alignment.maf.gz \
#     Rscript -e 'devtools::test(filter = "realAlignment")'
#
# The BreakpointsData package holds such alignments in GFF3 format (see
# https://github.com/oist/plessy_oikgenomes_drat), for instance
# system.file("extdata/Oidioi_pairwise_v3/OKI2018_I69_1.0__KUM-M3-7f.gff.gz",
#             package = "BreakpointsData").
#
# On thousands of alignments, with gaps of all widths and many sequences, they
# compare the functions with definitions written out by brute force, and check
# symmetries and invariants that the examples and the simulations are too
# small or too regular to exercise.  They take a few minutes.

realAlignment <- local({
  gb <- NULL
  function() {
    file <- Sys.getenv("GENOMICBREAKS_TEST_MAF")
    skip_if(file == "", "No real alignment: set GENOMICBREAKS_TEST_MAF to run these tests.")
    if (is.null(gb)) {
      # Some GFF3 files have their alignment blocks in `match` rows only: the
      # first call then warns and returns an empty object.
      gb <<- suppressWarnings(load_genomic_breaks(file))
      if (length(gb) == 0) gb <<- load_genomic_breaks(file, type = "match")
    }
    skip_if(length(gb) == 0, "No alignment was loaded from the file.")
    # The brute-force definitions are for one-to-one alignments.
    skip_if(any(countOverlaps(gb$query, gb$query, ignore.strand = TRUE) > 1) ||
              any(countOverlaps(granges(gb), granges(gb), ignore.strand = TRUE) > 1),
            "The alignment is not one-to-one.")
    skip_if(any(strand(gb) == "*"), "The alignment has unstranded ranges.")
    gb
  }
})

# Text descriptions of ranges, of GBreaks objects and of structural variants;
# with swapped = TRUE, as they are seen from the other genome.
txt <- function(gr) {
  if (length(gr) == 0) return(character(0))
  paste0(seqnames(gr), ":", start(gr), "-", end(gr), ":", strand(gr))
}
gbTxt <- function(gb) paste(txt(gb), txt(unstrand(gb$query)))
breaksTxt <- function(grl, f = identity)
  vapply(as.list(grl), \(g) paste(sort(txt(unstrand(f(g)))), collapse = " "), "")
svTxt <- function(sv, swapped = FALSE, more = NULL) {
  t <- txt(unstrand(granges(sv)))
  q <- txt(unstrand(sv$query))
  described <- if (swapped) paste(sv$type, q, t, strand(sv), breaksTxt(sv$qbreaks), breaksTxt(sv$tbreaks))
               else         paste(sv$type, t, q, strand(sv), breaksTxt(sv$tbreaks), breaksTxt(sv$qbreaks))
  if (!is.null(more)) described <- paste(described, more)
  sort(described)
}
# For each range of `a`: is it within one range of `b` on both genomes?
within2 <- function(a, b) {
  ht <- findOverlaps(granges(a), granges(b), type = "within", ignore.strand = TRUE)
  hq <- findOverlaps(unstrand(a$query), unstrand(b$query), type = "within")
  both <- paste(queryHits(ht), subjectHits(ht)) %in% paste(queryHits(hq), subjectHits(hq))
  seq_along(a) %in% queryHits(ht)[both]
}

test_that("coalescing and pair classes follow their definitions", {
  gb  <- realAlignment()
  coa <- coalesce_contigs(gb)
  expect_equal(gbTxt(coa), gbTxt(bruteCoalesce(gb)))
  expect_equal(gbTxt(coalesce_contigs(gb, tol = 1000)), gbTxt(bruteCoalesce(gb, tol = 1000)))
  expect_equal(gbTxt(coalesce_contigs(coa)), gbTxt(coa))
  classOf <- c("X Y" = "Col", "y x" = "Col",
               "X y" = "Inv", "x Y" = "Inv", "y X" = "Inv", "Y x" = "Inv",
               "x y" = "Flp", "Y X" = "Flp")
  for (g in list(gb, coa)) {
    tseq <- as.character(seqnames(g))
    name <- bruteWindowNames(g, 2)
    expected <- unname(classOf[name])
    expected[is.na(name)] <- "Scr"
    expected[c(tseq[-1] != tseq[-length(g)], TRUE)] <- "Bnd"
    expect_equal(as.character(flagPairs(g)$pairs), expected)
  }
  # One coalesced range less per colinear pair, and none left
  expect_equal(length(coa), length(gb) - sum(flagPairs(gb)$pairs == "Col"))
  expect_false(any(flagPairs(coa)$pairs == "Col"))
})

test_that("window names and places of transpositions follow their definitions", {
  coa <- coalesce_contigs(realAlignment())
  names <- windowPatterns(coa, 2:7)
  for (w in 2:7)
    expect_equal(names[[paste0("w", w)]], bruteWindowNames(coa, w))
  places <- transpositionPlaces(coa)
  brute  <- bruteTranslocations(coa)
  expect_equal(!is.na(places$payload), brute$tra)
  expect_equal(!is.na(places$site),    brute$trs)
})

test_that("bridge regions are the bases between colinear ranges", {
  gb  <- realAlignment()
  br  <- bridgeRegions(gb)
  col <- which(flagPairs(gb)$pairs == "Col")
  t <- granges(gb)
  q <- gb$query
  # Integer arithmetic: paste() writes the number 500000 as "5e+05".
  expectedT <- paste0(seqnames(t)[col], ":", end(t)[col] + 1L, "-", start(t)[col + 1L] - 1L, ":*")
  expectedQ <- paste0(seqnames(q)[col], ":", pmin(end(q)[col], end(q)[col + 1L]) + 1L, "-",
                      pmax(start(q)[col], start(q)[col + 1L]) - 1L, ":*")
  expect_equal(sort(gbTxt(br)), sort(paste(expectedT, expectedQ)))
  # Alignments and bridge regions together coalesce like the alignments.
  alignments <- gb
  mcols(alignments) <- mcols(alignments)["query"]
  mapped <- sort(c(alignments, br), ignore.strand = TRUE)
  expect_equal(gbTxt(coalesce_contigs(mapped)), gbTxt(coalesce_contigs(gb)))
  expect_true(all(width(bridgeRegions(mapped)) == 0))
})

test_that("structural variants are the same seen from the other genome or strand", {
  coa <- coalesce_contigs(realAlignment())
  sv  <- findSVs(coa)
  expect_gt(length(sv), 0)
  swapped <- findSVs(swap(coa, sort = TRUE))
  expect_equal(svTxt(swapped, swapped = TRUE), svTxt(sv))
  expect_equal(sort(swapped$name[swapped$type == "Tra"]), sort(sv$name[sv$type == "Tra"]))
  # Stranded objects give no structural variant without name.
  expect_false(anyNA(sv$name))
  # Reversing the query sequences flips the strand of the structural variants.
  skip_if(anyNA(seqlengths(coa$query)), "The lengths of the query sequences are unknown.")
  flip <- c("+" = "-", "-" = "+", "*" = "*")
  rev <- findSVs(sort(reverse(coa, query = TRUE), ignore.strand = TRUE))
  expect_equal(sort(paste(rev$type, txt(unstrand(granges(rev))), txt(unstrand(reverse(rev$query))),
                          flip[as.character(strand(rev))],
                          breaksTxt(rev$tbreaks), breaksTxt(rev$qbreaks, reverse))),
               svTxt(sv))
})

test_that("iterating at several scales keeps its invariants", {
  gb <- realAlignment()
  scales <- c(0, 500, 5000)
  sv <- iterateSVs(gb, scales = scales)
  remaining <- metadata(sv)$remaining
  expect_equal(score(sv), width(sv))
  # The unexplained structural variants are the ranges dropped at each scale,
  # before its first iteration; the others are at least as wide as the scale.
  unx   <- sv[sv$type == "Unx"]
  found <- sv[sv$type != "Unx"]
  expect_gt(length(unx), 0)
  expect_true(all(width(unx) < unx$scale | width(unx$query) < unx$scale))
  expect_true(all(unx$iteration == 0L))
  expect_true(all(found$iteration > 0L))
  expect_true(all(width(found) >= found$scale & width(found$query) >= found$scale))
  # Their breakpoint regions touch them, on their sequence.
  touching <- function(r, breaks) {
    r <- unstrand(r)
    n <- lengths(breaks)
    b <- unlist(breaks, use.names = FALSE)
    all(as.character(seqnames(b)) == rep(as.character(seqnames(r)), n) &
        (end(b) + 1L == rep(start(r), n) | start(b) - 1L == rep(end(r), n)))
  }
  expect_true(touching(granges(unx), unx$tbreaks))
  expect_true(touching(unx$query, unx$qbreaks))
  expect_true(all(lengths(unx$tbreaks) <= 2 & lengths(unx$qbreaks) <= 2))
  # Nothing more to find, and no colinear pair, in what remains
  expect_length(findSVs(remaining), 0)
  expect_false(any(flagPairs(remaining)$pairs == "Col"))
  # Every alignment is in a remaining range or in a structural variant, on
  # both genomes.  Overlapping inversions span different alignments on the
  # two genomes: an alignment can be in one of them on the target genome and
  # in another one on the query genome.
  overlapping <- sv[grepl("^(Twi|Dbl|Tpl) ", sv$name)]
  inOverlapping <- overlapsAny(granges(gb), granges(overlapping), type = "within", ignore.strand = TRUE) &
                   overlapsAny(unstrand(gb$query), unstrand(overlapping$query), type = "within")
  expect_true(all(within2(gb, remaining) | within2(gb, sv) | inOverlapping))
  # The same when the genomes are swapped, and when the alignments are given
  # in another order.
  other <- iterateSVs(swap(gb, sort = TRUE), scales = scales)
  expect_equal(svTxt(other, swapped = TRUE, more = paste(other$scale, other$iteration)),
               svTxt(sv, more = paste(sv$scale, sv$iteration)))
  expect_equal(sort(gbTxt(swap(remaining, sort = TRUE))), sort(gbTxt(metadata(other)$remaining)))
  set.seed(1)
  shuffled <- iterateSVs(gb[sample(length(gb))], scales = scales)
  expect_equal(gbTxt(shuffled), gbTxt(sv))
  expect_equal(gbTxt(metadata(shuffled)$remaining), gbTxt(remaining))
})

test_that("the windows follow their definition", {
  coa <- coalesce_contigs(realAlignment())
  w   <- findWindows(coa)
  expect_gt(length(w), 0)
  # The windows with a name are those in which findSVs() finds inversions.
  sv  <- findSVs(coa)
  inv <- sv[sv$type == "Inv"]
  expect_setequal(unique(paste(start(inv$index), end(inv$index), inv$name)),
                  paste(start(w$index), end(w$index), w$name)[!is.na(w$name)])
  # Two windows share a flank at most.
  first <- start(w$index) - 1L
  last  <- end(w$index) + 1L
  expect_true(all(first[-1] >= last[-length(w)]))
  # The same windows when the genomes are swapped
  s <- findWindows(swap(coa, sort = TRUE))
  expect_setequal(paste(txt(unstrand(granges(s))), txt(unstrand(s$query)), strand(s), s$pattern,
                        breaksTxt(s$tbreaks), breaksTxt(s$qbreaks)),
                  paste(txt(unstrand(w$query)), txt(unstrand(granges(w))), strand(w),
                        swappedPattern(w$pattern, strand(w)), breaksTxt(w$qbreaks), breaksTxt(w$tbreaks)))
  # What remains after iterateSVs() has no window of the list.
  remaining <- metadata(iterateSVs(coa))$remaining
  expect_true(all(is.na(findWindows(remaining)$name)))
  # The definition, by brute force, which needs query ranges that do not
  # overlap
  skip_if_not(isDisjoint(unstrand(coa$query)), "Query ranges overlap.")
  b <- bruteWindows(coa)
  expect_equal(paste(start(w$index) - 1L, width(w$index) + 2L, w$pattern, strand(w)),
               paste(b$start, b$width, b$pattern, b$strand))
})

test_that("variants planted in a self-alignment are found where they are", {
  gb <- realAlignment()
  # The target genome aligned to itself, at the positions of the alignments
  t <- granges(gb)
  mcols(t) <- NULL
  strand(t) <- "+"
  self <- GBreaks(target = t, query = unstrand(t))
  whole <- coalesce_contigs(self)
  expect_equal(length(whole), length(unique(as.character(seqnames(self)))))
  expect_length(iterateSVs(self), 0)
  # Plant inversions and moves to new sequences, on segments of 2 to 6
  # alignments, two alignments or more apart.
  set.seed(2)
  n    <- length(self)
  tseq <- as.character(seqnames(self))
  ts <- start(self); te <- end(self)
  qseq <- tseq; qs <- ts; qe <- te; st <- rep("+", n)
  expected <- character(0)
  for (s in unique(tseq)) {
    idx <- which(tseq == s)
    a <- 3
    repeat {
      len <- sample(2:6, 1)
      if (a + len - 1 > length(idx) - 2) break
      r <- idx[a]:idx[a + len - 1]
      S <- ts[r[1]]; E <- te[r[len]]
      kind <- sample(c("Inv a", "Tra A", "Tra a"), 1)
      if (kind != "Tra A") {     # Inverted: mirrored in its span, on the minus strand
        qs[r] <- S + E - te[r]; qe[r] <- S + E - ts[r]; st[r] <- "-"
      }
      if (kind != "Inv a") qseq[r] <- paste0("new", r[1])
      # On the strand of the rearranged ranges: minus when they are inverted
      svStrand <- if (kind == "Tra A") "+" else "-"
      expected <- c(expected, paste0(kind, " ", s, ":", S, "-", E, ":", svStrand, " ",
                                     qseq[r[1]], ":", S, "-", E, ":*"))
      a <- a + len + sample(2:40, 1)
    }
  }
  planted <- GBreaks(target = GRanges(tseq, IRanges(ts, te), strand = st),
                     query  = GRanges(qseq, IRanges(qs, qe)))
  sv <- iterateSVs(planted)
  expect_equal(sort(paste(sv$name, gbTxt(sv))), sort(expected))
  expect_true(all(sv$iteration == 1))
  expect_equal(sort(gbTxt(metadata(sv)$remaining)), sort(gbTxt(whole)))
})

test_that("zoomOn() cuts real alignments within the region", {
  gb <- realAlignment()
  sv <- iterateSVs(gb)
  skip_if(length(sv) == 0, "No structural variant in this alignment.")
  set.seed(3)
  for (i in sample(length(sv), min(20, length(sv)))) {
    region <- sv[i]
    for (expand in c(0, 1)) {
      z <- zoomOn(gb, region, expand)
      tpad <- ceiling(expand * width(region))
      qpad <- ceiling(expand * width(region$query))
      expect_true(all(seqnames(z) == seqnames(region)) && all(seqnames(z$query) == seqnames(region$query)))
      expect_true(all(start(z) >= start(region) - tpad & end(z) <= end(region) + tpad))
      expect_true(all(start(z$query) >= start(region$query) - qpad &
                        end(z$query) <= end(region$query) + qpad))
      # Each range is a part of one alignment, on both genomes.
      expect_true(all(within2(z, gb)))
      expect_equal(gbTxt(zoomOn(z, region, expand)), gbTxt(z))
    }
  }
})
