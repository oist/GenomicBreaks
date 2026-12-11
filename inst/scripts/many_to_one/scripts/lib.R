# Helpers for the exploration of many-to-one alignments (LAST tabular format).
suppressPackageStartupMessages({library(GenomicRanges)})
aln_dir <- file.path(Sys.getenv("CS_WORKDIR"), ".cache/m2o/aln")
# LAST tabular format: 0-based starts; on the minus strand, the start is in the
# reverse complement of the sequence.  Returns a list of two parallel GRanges
# (target, query), the strand of the pair, the score and the mismap probability.
read_tab <- function(id, rel) {
  f <- file.path(aln_dir, paste0(id, ".", rel, ".tab"))
  x <- read.delim(f, header = FALSE, comment.char = "#", stringsAsFactors = FALSE,
                  col.names = c("score","n1","s1","l1","st1","z1","n2","s2","l2","st2","z2","blocks","mismap","extra"),
                  fill = TRUE)
  fs <- function(s, l, st, z) ifelse(st == "+", s + 1L, z - s - l + 1L)
  t <- GRanges(x$n1, IRanges(fs(x$s1, x$l1, x$st1, x$z1), width = x$l1))
  q <- GRanges(x$n2, IRanges(fs(x$s2, x$l2, x$st2, x$z2), width = x$l2))
  sl <- function(z, n, lv) { v <- tapply(z, n, max); setNames(as.integer(v[lv]), lv) }
  seqlengths(t) <- sl(x$z1, x$n1, seqlevels(t)); seqlengths(q) <- sl(x$z2, x$n2, seqlevels(q))
  mm <- suppressWarnings(as.numeric(sub("mismap=", "", x$mismap)))
  list(t = t, q = q, strand = ifelse(x$st1 == x$st2, "+", "-"), score = x$score, mismap = mm)
}
# Bases of a genome by depth of coverage.
depth_bases <- function(gr) {
  cv <- coverage(gr)
  v <- unlist(lapply(cv, runValue)); l <- unlist(lapply(cv, runLength))
  b <- cut(v, c(-1, 0, 1, 2, 5, 10, Inf), labels = c("0", "1", "2", "3-5", "6-10", ">10"))
  c(tapply(as.numeric(l), b, sum, default = 0), max = max(v))
}
