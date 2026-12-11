# Do the many-to-one alignments give the same answer as the sequence searches of the previous
# investigation (results/inverted_ranges.tsv, results/transpositions.tsv)?
source(file.path(Sys.getenv("CS_WORKDIR"), ".cache/m2o/R/lib.R"))
fracDeep <- function(gr, cv, k = 2) {            # fraction of each range at depth k or more
  sapply(seq_along(gr), function(i) {
    r <- cv[[as.character(seqnames(gr)[i])]][start(gr)[i]:end(gr)[i]]
    sum(runLength(r)[runValue(r) >= k]) / length(r)
  })
}
maxDepth <- function(gr, cv) sapply(seq_along(gr), function(i) max(cv[[as.character(seqnames(gr)[i])]][start(gr)[i]:end(gr)[i]]))
inv <- read.delim("inverted_ranges.tsv", check.names = FALSE); tra <- read.delim("transpositions.tsv", check.names = FALSE)
res <- list(); rest <- list()
for (id in c("Oki_Kum", "Oki_Osa")) {
  cv <- lapply(c(m2m = "m2m", m2o = "m2o", m2of = "m2of", o2m = "o2m"), function(rel) { a <- read_tab(id, rel); list(t = coverage(a$t), q = coverage(a$q)) })
  for (what in c("inv", "tra")) {
    x <- get(what); x <- x[x$pair == id, ]
    tr <- GRanges(x$target_seq, IRanges(x$target_start, x$target_end)); qr <- GRanges(x$query_seq, IRanges(x$query_start, x$query_end))
    x$t_m2o <- fracDeep(tr, cv$m2o$t); x$t_m2of <- fracDeep(tr, cv$m2of$t); x$q_o2m <- fracDeep(qr, cv$o2m$q)
    x$t_m2m <- fracDeep(tr, cv$m2m$t); x$q_m2m <- fracDeep(qr, cv$m2m$q)
    x$t_m2m_max <- maxDepth(tr, cv$m2m$t); x$q_m2m_max <- maxDepth(qr, cv$m2m$q)
    if (what == "inv") res[[id]] <- x else rest[[id]] <- x
  }
}
inv2 <- do.call(rbind, res); tra2 <- do.call(rbind, rest)
write.table(inv2, "m2o/inverted_ranges_with_m2o_flags.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
write.table(tra2, "m2o/transpositions_with_m2o_flags.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
pc <- function(x) sprintf("%.1f", 100 * mean(x))
cat("Inverted ranges of the previous tables (BreakpointsData alignments), flags from the alignments made here\n")
for (id in names(res)) { x <- res[[id]]
  cat(sprintf("%s: n = %d | half or more of the range at depth >= 2: m2o target %s %%, m2o filtered target %s %%, o2m query %s %%, m2m target %s %%, m2m query %s %%, either m2o or o2m %s %%, either m2m %s %%\n",
      id, nrow(x), pc(x$t_m2o >= .5), pc(x$t_m2of >= .5), pc(x$q_o2m >= .5), pc(x$t_m2m >= .5), pc(x$q_m2m >= .5), pc(x$t_m2o >= .5 | x$q_o2m >= .5), pc(x$t_m2m >= .5 | x$q_m2m >= .5)))
  cat("  previous columns: colinear_copy_other_genome", pc(x$colinear_copy_other_genome %in% c(TRUE, "TRUE", "yes", 1)), "%; inverted_copy_own_genome", pc(x$inverted_copy_own_genome %in% c(TRUE, "TRUE", "yes", 1)),
      "%; last_other_copies_target_genome > 0", pc(x$last_other_copies_target_genome > 0), "%; last_other_copies_query_genome > 0", pc(x$last_other_copies_query_genome > 0), "%\n")
  prev <- (x$last_other_copies_target_genome > 0) | (x$last_other_copies_query_genome > 0) | x$colinear_copy_other_genome %in% c(TRUE, "TRUE", "yes", 1) | x$inverted_copy_own_genome %in% c(TRUE, "TRUE", "yes", 1)
  cat("  previous: any copy found\n"); print(table(previous_any_copy = prev, m2m_flag = x$t_m2m >= .5 | x$q_m2m >= .5, useNA = "ifany"))
  print(table(previous_any_copy = prev, m2o_or_o2m_flag = x$t_m2o >= .5 | x$q_o2m >= .5, useNA = "ifany"))
}
cat("\nvalues of the previous columns\n"); print(table(inv$colinear_copy_other_genome, useNA = "ifany")); print(table(inv$inverted_copy_own_genome, useNA = "ifany")); print(summary(inv$last_other_copies_target_genome))
cat("\nMoved ranges of the transpositions of the previous table\n")
for (id in names(rest)) { x <- rest[[id]]
  cat(sprintf("%s: n = %d | half or more at depth >= 2: m2o target %s %%, o2m query %s %%, either %s %%, m2m target %s %%, m2m query %s %%, either m2m %s %% | previous other_copies_target_genome > 0: %s %%\n",
      id, nrow(x), pc(x$t_m2o >= .5), pc(x$q_o2m >= .5), pc(x$t_m2o >= .5 | x$q_o2m >= .5), pc(x$t_m2m >= .5), pc(x$q_m2m >= .5), pc(x$t_m2m >= .5 | x$q_m2m >= .5), pc(x$other_copies_target_genome > 0)))
  print(table(previous_other_copies_target = x$other_copies_target_genome > 0, m2m_query_flag = x$q_m2m >= .5, useNA = "ifany"))
  print(table(previous_other_copies_target = x$other_copies_target_genome > 0, o2m_query_flag = x$q_o2m >= .5, useNA = "ifany"))
}
