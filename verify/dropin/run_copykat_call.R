#!/usr/bin/env Rscript
# Run copykat() from one R library, the way an OpenScPCA module calls it, and save
# what it returns. Run it once with CopyKAT-R and once with this repository's R
# package (r-package/copykat); compare.R then compares the two runs.
#
# Usage: run_copykat_call.R R_LIBRARY INPUT_DIR OUTPUT_DIR [name=value ...]
#
# INPUT_DIR holds matrix.mtx (genes x cells), genes.txt and barcodes.txt, and
# optionally normal_cells.txt. name=value pairs are passed to copykat() as strings
# or numbers (for example id.type=E KS.cut=0.05 distance=spearman n.cores=4).
args <- commandArgs(trailingOnly = TRUE)
.libPaths(c(args[1], .libPaths()))
suppressMessages({ library(copykat); library(Matrix) })
input <- normalizePath(args[2])
out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
setwd(out)

counts <- readMM(file.path(input, "matrix.mtx"))
rownames(counts) <- readLines(file.path(input, "genes.txt"))
colnames(counts) <- readLines(file.path(input, "barcodes.txt"))
normal <- ""
if (file.exists(file.path(input, "normal_cells.txt"))) normal <- readLines(file.path(input, "normal_cells.txt"))

# A dense matrix, as cell-type-ewings passes: CopyKAT-R cannot take a dgCMatrix
# unless a package such as SeuratObject that can convert it to a data frame is loaded.
call_args <- list(rawmat = as.matrix(counts), sam.name = "test", norm.cell.names = normal,
                  plot.genes = "FALSE", output.seg = "FALSE")
for (pair in args[-(1:3)]) {
  key <- sub("=.*", "", pair)
  value <- sub("^[^=]*=", "", pair)
  numeric <- suppressWarnings(as.numeric(value))
  call_args[[key]] <- if (is.na(numeric)) value else numeric
}
message("copykat from ", find.package("copykat"), " (", packageDescription("copykat")$Version, ")")
elapsed <- system.time(result <- do.call(copykat, call_args))[["elapsed"]]
saveRDS(result, "result.rds")
writeLines(format(elapsed), "elapsed.txt")
