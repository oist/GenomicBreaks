# Colinearity: colinearWithNext() (internal, R/flagPairs.R), used by
# bridgeRegions().  Two consecutive ranges are colinear when the window of two
# ranges that they form reads "X Y" or "y x": the class `Col` of flagPairs(),
# whose other classes are tested in test-flagPairs.R.  Unstranded objects are
# tested in test-strandless.R and zero-width ranges in test-zeroWidth.R.

test_that("colinear pairs follow the definition", {
  set.seed(1)
  sims <- loadSimulations(60)
  all4 <- concatenatePatterns(allSignedPermutations(4))
  gb <- combineObjects(c(sims, lapply(sims[1:4], \(g) withStrandedBridges(adjacent(g))),
                         list(all4, jitterGaps(all4))))
  colinear <- list()
  for (tol in c(Inf, 15)) {
    colinear[[as.character(tol)]] <- colinearWithNext(gb, tol)
    expect_equal(colinear[[as.character(tol)]],
                 bruteWindowNames(gb, 2, tol) %in% c("X Y", "y x"))
  }
  expect_gt(sum(colinear[["Inf"]]), 10)
  expect_lt(sum(colinear[["15"]]), sum(colinear[["Inf"]]))
})

test_that("the strand of the query ranges is ignored", {
  set.seed(1)
  all4 <- concatenatePatterns(allSignedPermutations(4))
  expect_identical(colinearWithNext(randomQueryStrands(all4)), colinearWithNext(all4))
})

test_that("a range on the * strand is read on each strand", {
  pair <- function(strands, query)
    GBreaks(target = GRanges(paste0(c("chrA:100-190:", "chrA:200-290:"), strands)),
            query  = GRanges(paste0("chrB:", query)))
  forward <- c("100-190", "200-290")
  reverse <- c("200-290", "100-190")
  colinear <- function(gb) colinearWithNext(gb)[1]
  expect_true (colinear(pair(c("+", "*"), forward)))
  expect_false(colinear(pair(c("+", "*"), reverse)))
  expect_true (colinear(pair(c("*", "-"), reverse)))
  expect_false(colinear(pair(c("*", "-"), forward)))
  expect_false(colinear(pair(c("*", "+"), reverse)))
  expect_true (colinear(pair(c("*", "*"), forward)))
  expect_true (colinear(pair(c("*", "*"), reverse)))
})

test_that("with ambiguous adjacency, ranges can be colinear and form a payload region", {
  # The query ranges of ranges 2 and 3 overlap, and both immediately precede
  # the query range of range 1: on the minus strand, ranges 1 and 2 are
  # colinear, and ranges 1 2 3 are a payload region.
  gb <- GBreaks(target = GRanges(c("chrA:100-190:-", "chrA:200-290:-", "chrA:300-390:-")),
                query  = GRanges(c("chrB:210-300",   "chrB:50-190",    "chrB:100-200")))
  expect_true(colinearWithNext(gb)[1])
  expect_equal(transpositionPlaces(gb)$payload[1], 2L)
})

test_that("empty and single-range objects have no colinear pair", {
  expect_identical(colinearWithNext(exampleColinear3[0]), logical(0))
  expect_identical(colinearWithNext(exampleColinear3[1]), FALSE)
})

test_that("bridge regions of the help page examples", {
  br <- bridgeRegions(exampleColinear5)
  expect_equal(as.character(br), c("chrA:191-199", "chrA:291-299", "chrA:391-399", "chrA:491-499"))
  expect_equal(as.character(br$query), c("chrB:191-199", "chrB:291-299", "chrB:391-399", "chrB:491-499"))
  # Adjacent alignments give bridge regions of width zero.
  br <- bridgeRegions(exampleColinear3)
  expect_equal(as.character(br), c("chrA:201-200", "chrA:301-300"))
  expect_equal(as.character(br$query), c("chrB:201-200", "chrB:301-300"))
})

test_that("bridge regions are the gaps between colinear neighbours", {
  sims <- loadSimulations(30)
  # Stranded and unstranded objects, and objects that contain mapped regions
  objects <- c(sims, lapply(sims[1:15], unstrand),
               lapply(sims[1:10], \(g) withBridges(g)),
               list(exampleColinear5, reverse(exampleColinear5) |> sort(ignore.strand = TRUE),
                    unstrand(reverse(exampleColinear5) |> sort(ignore.strand = TRUE))))
  n <- 0
  for (gb in objects) {
    col <- which(colinearWithNext(gb))
    q   <- gb$query
    # The bases between the two ranges of each pair, whatever their order on
    # the query genome
    target <- GRanges(seqnames(gb)[col], IRanges(end(gb)[col] + 1, start(gb)[col + 1] - 1))
    query  <- GRanges(seqnames(q)[col],
                      IRanges(pmin(end(q)[col], end(q)[col + 1]) + 1,
                              pmax(start(q)[col], start(q)[col + 1]) - 1))
    br <- bridgeRegions(gb)
    expect_equal(as.character(br), as.character(target))
    expect_equal(as.character(br$query), as.character(query))
    n <- n + length(br)
  }
  expect_gt(n, 300)
})

test_that("bridge regions of ranges in reverse order pair the same junctions", {
  # Target ranges 1 2 3 are in the order 3 2 1 on the query genome: the bridge
  # between 1 and 2 is the second one on the query genome.
  gb <- GBreaks(target = GRanges(c("chrA:100-190", "chrA:200-290", "chrA:321-400")),
                query  = GRanges(c("chrB:321-400", "chrB:200-290", "chrB:100-190")))
  for (s in c("-", "*")) {
    strand(gb) <- s
    br <- bridgeRegions(gb)
    expect_equal(as.character(br), c("chrA:191-199", "chrA:291-320"))
    expect_equal(as.character(br$query), c("chrB:291-320", "chrB:191-199"))
  }
})

test_that("objects without bridge region give an empty object with the same columns", {
  # coalesce_contigs() adds a score, which bridge regions do not have.
  for (gb in list(exampleInversion, exampleColinear3[0], exampleColinear3[1],
                  coalesce_contigs(exampleInversion))) {
    br <- bridgeRegions(gb)
    expect_s4_class(br, "GBreaks")
    expect_length(br, 0)
    expect_equal(names(mcols(br)), "query")
    expect_s4_class(br$query, "GRanges")
    expect_equal(seqlevels(br), seqlevels(gb))
  }
  expect_equal(names(mcols(bridgeRegions(exampleColinear3))), "query")
})
