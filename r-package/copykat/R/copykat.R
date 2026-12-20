
# File names, per CopyKAT-R release. NULL: that release does not write the file.
.file_names <- list(
  "1.1.0" = list(
    gene_by_cell = "CNA_raw_results_gene_by_cell.txt",
    raw_bins = NULL,
    final = "CNA_results.txt",
    clusters = "clustering_results.rds",
    heatmap = "heatmap.jpeg",
    cell_line_final = "CNA_results.txt",
    cell_line_clusters = "clustering_results.rds",
    cell_line_heatmap = "heatmap.jpeg",
    mm10_final = "CNA_results.txt",
    mm10_clusters = "clustering_results.rds"
  ),
  "1.2.5" = list(
    gene_by_cell = "raw_results_gene_by_cell.txt",
    raw_bins = "raw_results_bin_by_cell.txt",
    final = "final_results_bin_by_cell.txt",
    clusters = NULL,
    heatmap = "bin_by_cell_heatmap.jpeg",
    cell_line_final = "raw_results_bin_by_cell.txt",
    cell_line_clusters = "raw_results_cell_clusters.rds",
    cell_line_heatmap = "raw_results_bin_by_cell_heatmap.jpeg",
    mm10_final = "CNA_results.txt",
    mm10_clusters = "clustering_results.rds"
  )
)

.r_version <- function() {
  version <- getOption("copykat.r_version", Sys.getenv("COPYKAT_R_VERSION", "1.2.5"))
  if (!version %in% names(.file_names)) {
    stop("copykat.r_version / COPYKAT_R_VERSION must be \"1.2.5\" or \"1.1.0\", not \"", version, "\"")
  }
  version
}

#' The Python interpreter that runs CopyKAT-Py
#'
#' Taken from options(copykat.python), then the environment variable
#' COPYKAT_PYTHON, then python3 on the PATH.
copykat_backend <- function() {
  python <- getOption("copykat.python", Sys.getenv("COPYKAT_PYTHON", ""))
  if (!nzchar(python)) python <- Sys.which("python3")
  if (!nzchar(python)) {
    stop("copykat: no Python found. Install copykat-py and set COPYKAT_PYTHON to its interpreter.")
  }
  unname(python)
}

.read_f64 <- function(path, nrow) {
  n <- file.size(path) / 8
  values <- readBin(path, what = "double", n = n, size = 8, endian = "little")
  if (missing(nrow)) values else matrix(values, nrow = nrow)
}

.read_lines <- function(path) readLines(path, encoding = "UTF-8", warn = FALSE)

# CopyKAT-R's default for rawmat, kept so the signature matches
utils::globalVariables("rawdata")

copykat <- function(rawmat = rawdata, id.type = "S", cell.group = "", cell.line = "no", ngene.chr = 5,
                    min.gene.per.cell = 200, LOW.DR = 0.05, UP.DR = 0.1, win.size = 25, norm.cell.names = "",
                    KS.cut = 0.1, sam.name = "", distance = "euclidean", test.emd = "FALSE",
                    output.seg = "FALSE", plot.genes = "TRUE", genome = "hg20", n.cores = 1) {
  start_time <- Sys.time()
  version <- .r_version()
  names_for <- .file_names[[version]]
  sample.name <- paste(sam.name, "_copykat_", sep = "")

  if (!distance %in% c("euclidean", "pearson", "spearman")) {
    stop("copykat: distance must be \"euclidean\", \"pearson\" or \"spearman\"")
  }
  if (!genome %in% c("hg20", "mm10")) stop("copykat: genome must be \"hg20\" or \"mm10\"")
  if (length(cell.group) > 1 || test.emd == "TRUE") {
    message("copykat: cell.group and test.emd only add side bars to CopyKAT-R's heatmap; they are ignored here")
  }

  # Inputs ---------------------------------------------------------------------
  io <- tempfile("copykat-")
  in_dir <- file.path(io, "in")
  out_dir <- file.path(io, "out")
  dir.create(in_dir, recursive = TRUE)
  on.exit(unlink(io, recursive = TRUE), add = TRUE)

  if (is.null(rownames(rawmat)) || is.null(colnames(rawmat))) {
    stop("copykat: rawmat needs gene names as row names and cell names as column names")
  }
  counts <- methods::as(methods::as(rawmat, "CsparseMatrix"), "generalMatrix")
  Matrix::writeMM(counts, file.path(in_dir, "matrix.mtx"))
  writeLines(rownames(rawmat), file.path(in_dir, "genes.txt"), useBytes = TRUE)
  writeLines(colnames(rawmat), file.path(in_dir, "barcodes.txt"), useBytes = TRUE)
  normal <- as.character(norm.cell.names)
  normal <- normal[nzchar(normal)]
  if (length(normal) > 0) writeLines(normal, file.path(in_dir, "normal_cells.txt"), useBytes = TRUE)

  args <- c(
    "-m", "copykat_py.r_bridge",
    "--input", shQuote(in_dir), "--output", shQuote(out_dir),
    "--r-version", version,
    "--id-type", shQuote(id.type),
    "--cell-line", cell.line,
    "--ngene-chr", ngene.chr,
    "--min-gene-per-cell", min.gene.per.cell,
    "--low-dr", format(LOW.DR, digits = 17),
    "--up-dr", format(UP.DR, digits = 17),
    "--win-size", win.size,
    "--ks-cut", format(KS.cut, digits = 17),
    "--sam-name", shQuote(sam.name),
    "--distance", distance,
    "--genome", genome,
    "--n-cores", n.cores
  )
  if (output.seg == "TRUE") args <- c(args, "--output-seg")

  # Run --------------------------------------------------------------------------
  status <- system2(copykat_backend(), args)
  if (!identical(status, 0L)) {
    stop("copykat: CopyKAT-Py failed (exit status ", status, "); its messages are above")
  }

  # Results ----------------------------------------------------------------------
  cells <- .read_lines(file.path(out_dir, "cells.txt"))
  coords <- read.delim(file.path(out_dir, "coords.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
  mat.adj <- .read_f64(file.path(out_dir, "mat_adj.f64"), nrow = nrow(coords))
  colnames(mat.adj) <- cells
  CNAmat <- cbind(coords, mat.adj)

  RNA.copycat <- read.delim(file.path(out_dir, "gene_by_cell.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
  write.table(RNA.copycat, paste(sample.name, names_for$gene_by_cell, sep = ""), sep = "\t", row.names = FALSE, quote = F)
  rm(RNA.copycat)

  merge <- as.matrix(read.table(file.path(out_dir, "hclust_merge.tsv"), colClasses = "integer"))
  dimnames(merge) <- NULL
  hcc <- structure(
    list(
      merge = merge,
      height = .read_f64(file.path(out_dir, "hclust_height.f64")),
      order = as.integer(.read_lines(file.path(out_dir, "hclust_order.txt"))),
      labels = cells,
      method = "ward.D",
      call = quote(hclust(d = d, method = "ward.D")),
      dist.method = if (distance == "euclidean") "euclidean" else NULL
    ),
    class = "hclust"
  )

  heatmap_name <- if (cell.line == "yes") names_for$cell_line_heatmap else names_for$heatmap
  if (file.exists(file.path(out_dir, "heatmap.jpeg")) && genome == "hg20") {
    file.copy(file.path(out_dir, "heatmap.jpeg"), paste(sample.name, heatmap_name, sep = ""), overwrite = TRUE)
  }

  if (genome == "hg20" && file.exists(file.path(out_dir, "bins.f64")) && !is.null(names_for$raw_bins)) {
    bins <- .read_f64(file.path(out_dir, "bins.f64"), nrow = nrow(coords))
    colnames(bins) <- cells
    write.table(cbind(coords, bins), paste(sample.name, names_for$raw_bins, sep = ""), sep = "\t", row.names = FALSE, quote = F)
    rm(bins)
  }

  # Cell-line mode: no calls --------------------------------------------------------
  if (cell.line == "yes") {
    write.table(CNAmat, paste(sample.name, names_for$cell_line_final, sep = ""), sep = "\t", row.names = FALSE, quote = F)
    saveRDS(hcc, file = paste(sample.name, names_for$cell_line_clusters, sep = ""))
    reslts <- list(CNAmat, hcc)
    names(reslts) <- c("CNAmat", "hclustering")
    print(Sys.time() - start_time)
    return(reslts)
  }

  clusters_name <- if (genome == "mm10") names_for$mm10_clusters else names_for$clusters
  if (!is.null(clusters_name)) saveRDS(hcc, file = paste(sample.name, clusters_name, sep = ""))

  com.preN <- .read_lines(file.path(out_dir, "prediction.txt"))
  names(com.preN) <- cells

  # From here on as CopyKAT-R writes it
  "%!in%" <- function(x, y) !("%in%"(x, y))
  ndef <- colnames(rawmat)[which(colnames(rawmat) %!in% names(com.preN))]
  if (length(ndef) > 0) {
    res <- data.frame(cbind(c(names(com.preN), ndef), c(com.preN, rep("not.defined", length(ndef)))))
    colnames(res) <- c("cell.names", "copykat.pred")
  } else {
    res <- data.frame(cbind(names(com.preN), com.preN))
    colnames(res) <- c("cell.names", "copykat.pred")
  }
  write.table(res, paste(sample.name, "prediction.txt", sep = ""), sep = "\t", row.names = FALSE, quote = FALSE)

  final_name <- if (genome == "mm10") names_for$mm10_final else names_for$final
  write.table(CNAmat, paste(sample.name, final_name, sep = ""), sep = "\t", row.names = FALSE, quote = F)

  if (output.seg == "TRUE" && file.exists(file.path(out_dir, "CNA_results.seg"))) {
    file.copy(file.path(out_dir, "CNA_results.seg"), paste(sample.name, "CNA_results.seg", sep = ""), overwrite = TRUE)
  }

  reslts <- list(res, CNAmat, hcc)
  names(reslts) <- c("prediction", "CNAmat", "hclustering")
  print(Sys.time() - start_time)
  reslts
}
