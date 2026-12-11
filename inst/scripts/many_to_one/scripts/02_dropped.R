# What the reduction from many-to-one to one-to-one removes.
source(file.path(Sys.getenv("CS_WORKDIR"), ".cache/m2o/R/lib.R"))
ids <- c("Oki_Kum", "Kum_Oki", "Oki_Osa", "Osa_Oki")
classify <- function(id, tandem = 1e4) {
  m <- read_tab(id, "m2o"); o <- read_tab(id, "o2o")
  # Parent of each one-to-one alignment: the many-to-one alignment that contains it on both genomes.
  h <- findOverlaps(o$t, m$t, type = "within"); i <- queryHits(h); j <- subjectHits(h)
  ok <- as.character(seqnames(o$q))[i] == as.character(seqnames(m$q))[j] &
        start(o$q)[i] >= start(m$q)[j] & end(o$q)[i] <= end(m$q)[j] & o$strand[i] == m$strand[j]
  i <- i[ok]; j <- j[ok]
  npar <- tabulate(i, length(o$t))
  keptT <- tapply(width(o$t)[i], factor(j, seq_along(m$t)), sum, default = 0)
  keptQ <- tapply(width(o$q)[i], factor(j, seq_along(m$t)), sum, default = 0)
  d <- data.frame(pair = id, tseq = as.character(seqnames(m$t)), tstart = start(m$t), tend = end(m$t),
                  qseq = as.character(seqnames(m$q)), qstart = start(m$q), qend = end(m$q), strand = m$strand,
                  score = m$score, mismap = m$mismap, keptT = as.numeric(keptT) / width(m$t),
                  keptQ = as.numeric(keptQ) / width(m$q))
  # Target bases of each many-to-one alignment covered by one-to-one alignments that are not its children.
  h2 <- findOverlaps(m$t, o$t); a <- queryHits(h2); b <- subjectHits(h2)
  child <- paste(b, a) %in% paste(i, j)
  a <- a[!child]; b <- b[!child]
  ov <- width(pintersect(m$t[a], o$t[b]))
  d$other <- as.numeric(tapply(ov, factor(a, seq_along(m$t)), sum, default = 0)) / width(m$t)
  # Winner: the other one-to-one alignment that covers most of the target range.
  ord <- order(a, -ov); a2 <- a[ord]; b2 <- b[ord]; first <- !duplicated(a2)
  win <- rep(NA_integer_, length(m$t)); win[a2[first]] <- b2[first]
  d$wqseq <- as.character(seqnames(o$q))[win]; d$wqstart <- start(o$q)[win]; d$wqend <- end(o$q)[win]
  d$wstrand <- o$strand[win]
  dist <- ifelse(!is.na(win) & d$qseq == d$wqseq, pmax(0, pmax(d$qstart, d$wqstart) - pmin(d$qend, d$wqend) - 1), NA)
  d$qdist <- dist
  d$status <- ifelse(d$keptT >= 0.95, "kept", ifelse(d$keptT > 0, "trimmed", "dropped"))
  d$reason <- ifelse(d$status == "kept", "", ifelse(d$other >= 0.5, "other copy kept", "no copy kept"))
  d$place <- ifelse(d$reason != "other copy kept", "",
              ifelse(is.na(dist), "other sequence", ifelse(dist <= tandem, "same sequence, within 10 kb", "same sequence, farther")))
  d$orient <- ifelse(d$reason != "other copy kept", "", ifelse(d$strand == d$wstrand, "direct", "inverted"))
  attr(d, "npar") <- table(npar)
  d
}
all <- lapply(ids, classify)
for (d in all) { cat(d$pair[1], "parents per one-to-one alignment:"); print(attr(d, "npar")) }
d <- do.call(rbind, all)
d$qwidth <- d$qend - d$qstart + 1; d$twidth <- d$tend - d$tstart + 1
write.table(d, gzfile("m2o/m2o_alignments_classified.tsv.gz"), sep = "\t", quote = FALSE, row.names = FALSE)
s <- aggregate(cbind(n = 1, query_bases = d$qwidth * (1 - d$keptQ), target_bases = d$twidth * (1 - d$keptT)) ~ pair + status + reason + place + orient, d, sum)
s <- s[order(match(s$pair, ids), s$status, s$reason, s$place, s$orient), ]
write.table(s, "m2o/m2o_reduction_summary.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(s, row.names = FALSE)
cat("\nmismap of the many-to-one alignments by status and reason (quartiles)\n")
print(aggregate(mismap ~ pair + status + reason, d, function(x) paste(signif(quantile(x, c(.25, .5, .75)), 2), collapse = " / ")), row.names = FALSE)
cat("\nmedian width on the query genome\n")
print(aggregate(qwidth ~ pair + status + reason, d, median), row.names = FALSE)
