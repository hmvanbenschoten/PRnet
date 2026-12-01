# Dump the full colData of the ToxicoSet's rna assay, which carries the
# per-array LDH and DNA readouts as well as the dose/duration fields.
#   Rscript scripts/dump_tggates_coldata.R <toxicoset.rds> <out.csv>
suppressMessages(library(CoreGx)); suppressMessages(library(ToxicoGx))
args <- commandArgs(trailingOnly = TRUE)
ts <- readRDS(args[1])
cd <- as.data.frame(SummarizedExperiment::colData(ts@molecularProfiles[[1]]))
cat("ToxicoSet annotation name:", ts@annotation$name, "\n")
cat("colData:", nrow(cd), "rows x", ncol(cd), "cols\n")
cat("columns:", paste(colnames(cd), collapse = ", "), "\n")
for (h in intersect(c("LDH", "DNA"), colnames(cd))) {
  cat("\n--", h, "--\n"); print(summary(cd[[h]]))
}
write.csv(cd, args[2], row.names = FALSE)
