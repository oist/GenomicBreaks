# Common setup for the work on BreakpointsData (installed from the tarball of the cloned drat repository)
source(file.path(Sys.getenv("CS_WORKDIR"), ".cache", "gbsetup.R"))
suppressPackageStartupMessages(library(rtracklayer))     # import.gff3(), for load_genomic_breaks()
bpdir  <- file.path(cache, "bpdata")
extdata <- system.file("extdata", package = "BreakpointsData")
stopifnot(as.character(packageVersion("BreakpointsData")) == "3.11.0")
alignmentFiles <- function() {
  dirs <- c("Oidioi_pairwise_v3", "Ciona_pairwise_v3", "Insects_pairwise_v3", "Nematodes_pairwise", "Muntjaks", "hg38_mm10")
  f <- unlist(lapply(dirs, \(d) list.files(file.path(extdata, d), pattern = "[.]gff3?([.]gz)?$", full.names = TRUE)))
  data.frame(set = basename(dirname(f)), name = sub("([.]07[.]postmasked)?[.]gff3?([.]gz)?$", "", basename(f)), file = f)
}
# The alignment blocks are `match_part` rows where the file has them, `match` rows otherwise
loadAlignment <- function(file) {
  gb <- load_genomic_breaks(file)
  if (length(gb) == 0) gb <- load_genomic_breaks(file, type = "match")
  gb
}
