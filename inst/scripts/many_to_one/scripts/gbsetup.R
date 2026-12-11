source("/home/claude/work/setup.R")
invisible(loadNamespace("Rcpp"))
`_GenomicBreaks_readMAF` <- getNativeSymbolInfo("_GenomicBreaks_readMAF", dyn.load("/tmp/gbso/gb.so"))
cache <- file.path(Sys.getenv("CS_WORKDIR"), ".cache")
