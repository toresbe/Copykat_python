#!/usr/bin/env Rscript
# Compare two runs of run_copykat_call.R: CopyKAT-R (A) and the drop-in (B).
#
# Usage: compare.R RUN_A RUN_B
#
# Prints one line per check and exits with status 1 if a call differs.
args <- commandArgs(trailingOnly = TRUE)
a_dir <- args[1]; b_dir <- args[2]
a <- readRDS(file.path(a_dir, "result.rds"))
b <- readRDS(file.path(b_dir, "result.rds"))
line <- function(what, ok, detail = "") cat(sprintf("%-40s %-6s %s\n", what, if (ok) "same" else "DIFF", detail))

cat(sprintf("%-40s %s\n", "returned elements, A", paste(names(a), collapse = ", ")))
line("returned elements", identical(names(a), names(b)))

calls_same <- TRUE
if (!is.null(a$prediction)) {
  pa <- setNames(a$prediction$copykat.pred, a$prediction$cell.names)
  pb <- setNames(b$prediction$copykat.pred, b$prediction$cell.names)
  line("prediction: cells, in order", identical(names(pa), names(pb)))
  common <- intersect(names(pa), names(pb))
  differing <- sum(pa[common] != pb[common])
  calls_same <- differing == 0 && setequal(names(pa), names(pb))
  tab <- table(pa)
  line("prediction: calls", calls_same,
       sprintf("%d of %d differ; A: %s", differing, length(pa), paste(names(tab), tab, sep = "=", collapse = " ")))
  line("prediction: data frame identical", identical(a$prediction, b$prediction))
}

ca <- a$CNAmat; cb <- b$CNAmat
line("CNAmat: dimensions", identical(dim(ca), dim(cb)), paste(dim(ca), collapse = " x "))
line("CNAmat: column names", identical(colnames(ca), colnames(cb)))
num_a <- data.matrix(ca); num_b <- data.matrix(cb)
max_diff <- max(abs(num_a - num_b))
line("CNAmat: values within 1e-8", max_diff < 1e-8, sprintf("max |A - B| = %.3g", max_diff))

ha <- a$hclustering; hb <- b$hclustering
line("hclustering: merge", identical(ha$merge, hb$merge))
line("hclustering: order", identical(ha$order, hb$order))
line("hclustering: labels", identical(ha$labels, hb$labels))
line("hclustering: height within 1e-8", isTRUE(all.equal(ha$height, hb$height, tolerance = 1e-8)),
     sprintf("max |A - B| = %.3g", max(abs(ha$height - hb$height))))

files_a <- sort(setdiff(list.files(a_dir), c("result.rds", "elapsed.txt")))
files_b <- sort(setdiff(list.files(b_dir), c("result.rds", "elapsed.txt")))
line("output files: same names", identical(files_a, files_b),
     paste(c(paste("A only:", setdiff(files_a, files_b)), paste("B only:", setdiff(files_b, files_a))), collapse = "; "))
for (f in intersect(files_a, files_b)) {
  if (grepl("\\.txt$", f)) {
    ta <- read.delim(file.path(a_dir, f), check.names = FALSE, stringsAsFactors = FALSE)
    tb <- read.delim(file.path(b_dir, f), check.names = FALSE, stringsAsFactors = FALSE)
    same_shape <- identical(dim(ta), dim(tb)) && identical(colnames(ta), colnames(tb))
    nums <- vapply(ta, is.numeric, logical(1))
    text_same <- same_shape && identical(ta[!nums], tb[!nums])
    d <- if (same_shape && any(nums)) max(abs(data.matrix(ta[nums]) - data.matrix(tb[nums]))) else 0
    line(paste("file", f), same_shape && text_same && d < 1e-8, sprintf("max |A - B| = %.3g", d))
  } else if (grepl("\\.rds$", f)) {
    ra <- readRDS(file.path(a_dir, f)); rb <- readRDS(file.path(b_dir, f))
    line(paste("file", f), identical(ra$merge, rb$merge) && identical(ra$order, rb$order))
  }
}
cat(sprintf("%-40s A %s s, B %s s\n", "elapsed",
            readLines(file.path(a_dir, "elapsed.txt")), readLines(file.path(b_dir, "elapsed.txt"))))
cat(if (calls_same) "VERDICT: same calls\n" else "VERDICT: calls differ\n")
quit(status = if (calls_same) 0 else 1)
