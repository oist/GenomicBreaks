source(file.path(Sys.getenv("CS_WORKDIR"), ".cache/m2o/R/lib.R"))
ids <- c("Oki_Kum", "Kum_Oki", "Oki_Osa", "Osa_Oki")
rels <- c("m2m", "m2o", "m2of", "o2m", "o2o", "o2of")
out <- do.call(rbind, lapply(ids, function(id) do.call(rbind, lapply(rels, function(rel) {
  a <- read_tab(id, rel)
  rbind(data.frame(pair = id, relation = rel, genome = "target", n = length(a$t), t(depth_bases(a$t)), check.names = FALSE),
        data.frame(pair = id, relation = rel, genome = "query",  n = length(a$q), t(depth_bases(a$q)), check.names = FALSE))
}))))
write.table(out, "m2o/depth_by_relation.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(out, row.names = FALSE)
