# @treatmentResponse$profiles is one row per compound x duration x replicate,
# aligned with $info by rowname.
suppressMessages(library(CoreGx)); suppressMessages(library(ToxicoGx))
args <- commandArgs(trailingOnly = TRUE)
ts <- readRDS(args[1]); tr <- ts@treatmentResponse
p <- tr$profiles; i <- tr$info
stopifnot(identical(rownames(p), rownames(i)))
out <- data.frame(sens_rowname = rownames(p), drugid = i$treatmentid,
                  duration_h = i$duration_h, replicate = i$replicate,
                  slope_recomputed = p$slope_recomputed,
                  auc_recomputed = p$auc_recomputed, stringsAsFactors = FALSE)
write.csv(out, args[2], row.names = FALSE)
cat("rows:", nrow(out), " compounds:", length(unique(out$drugid)), "\n")
cat("slope NA:", sum(is.na(out$slope_recomputed)), " auc NA:", sum(is.na(out$auc_recomputed)), "\n")
cat("slope range:", paste(range(out$slope_recomputed, na.rm=TRUE), collapse=" .. "), "\n")
cat("auc range:", paste(range(out$auc_recomputed, na.rm=TRUE), collapse=" .. "), "\n")
