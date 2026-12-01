# Dump the rowData of the ToxicoSet's rna assay: the Ensembl-keyed feature
# table (BrainArray-style custom CDF) that the LINCS gene list is mapped onto.
#   Rscript scripts/dump_tggates_rowdata.R <toxicoset.rds> <out.csv>
suppressMessages(library(CoreGx)); suppressMessages(library(ToxicoGx))
args <- commandArgs(trailingOnly = TRUE)
ts <- readRDS(args[1])
rd <- as.data.frame(SummarizedExperiment::rowData(ts@molecularProfiles[[1]]))
cat("rowData:", nrow(rd), "features x", ncol(rd), "cols\n")
cat("columns:", paste(colnames(rd), collapse = ", "), "\n")
write.csv(rd, args[2], row.names = FALSE)
