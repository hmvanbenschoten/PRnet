# Melt @treatmentResponse$raw (670 x 4 arms x {Dose,Viability}) to one row per
# ARRAY, using $info's per-arm barcodes to attach the CEL identity. The raw
# array's column order (Control, doses1, doses2, doses3) is positional and maps
# onto info's (Control, Low, Middle, High) barcode columns.
suppressMessages(library(CoreGx)); suppressMessages(library(ToxicoGx))
args <- commandArgs(trailingOnly = TRUE)   # <toxicoset.rds> <out.csv>
ts <- readRDS(args[1])
tr <- ts@treatmentResponse
info <- tr$info; raw <- tr$raw
arms <- c("Control","doses1","doses2","doses3")
bcol <- c("Control","Low","Middle","High")
stopifnot(identical(dimnames(raw)[[2]], arms))
out <- do.call(rbind, lapply(seq_along(arms), function(j) data.frame(
  sens_rowname = rownames(info), drugid = info$treatmentid,
  duration_h = info$duration_h, replicate = info$replicate,
  dose_arm = bcol[j],
  barcode = as.character(info[[bcol[j]]]),
  dose_raw = as.numeric(raw[, j, "Dose"]),
  viability = as.numeric(raw[, j, "Viability"]),
  stringsAsFactors = FALSE)))
write.csv(out, args[2], row.names = FALSE)
cat("rows:", nrow(out), " info rows:", nrow(info), " compounds:", length(unique(out$drugid)), "\n")
cat("viability NA:", sum(is.na(out$viability)), " range:",
    paste(round(range(out$viability, na.rm=TRUE),3), collapse=" .. "), "\n")
cat("blank/NA barcodes:", sum(is.na(out$barcode) | out$barcode==""), "\n")
cat("\nper-arm:\n"); print(table(out$dose_arm, useNA="ifany"))
cat("\nviability by arm (median):\n")
print(tapply(out$viability, out$dose_arm, median, na.rm=TRUE))
