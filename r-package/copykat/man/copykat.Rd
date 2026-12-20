\name{copykat}
\alias{copykat}
\title{Copy number estimation from scRNA-seq data, computed by CopyKAT-Py}
\description{
The copykat() function of CopyKAT-R, with the same arguments, output files and
return value, computed by CopyKAT-Py.
}
\usage{
copykat(rawmat = rawdata, id.type = "S", cell.group = "", cell.line = "no",
  ngene.chr = 5, min.gene.per.cell = 200, LOW.DR = 0.05, UP.DR = 0.1,
  win.size = 25, norm.cell.names = "", KS.cut = 0.1, sam.name = "",
  distance = "euclidean", test.emd = "FALSE", output.seg = "FALSE",
  plot.genes = "TRUE", genome = "hg20", n.cores = 1)
}
\arguments{
\item{rawmat}{raw UMI count matrix, genes in rows and cells in columns; a matrix or any \pkg{Matrix} sparse matrix.}
\item{id.type}{gene id type: "S" (symbol) or "E" (Ensembl).}
\item{cell.group}{ignored: in CopyKAT-R it only adds a heatmap side bar.}
\item{cell.line}{"yes" for a pure cell line, otherwise "no".}
\item{ngene.chr}{minimal number of genes per chromosome for a cell to be kept.}
\item{min.gene.per.cell}{minimal number of genes per cell.}
\item{LOW.DR}{minimal detection rate of a gene for smoothing.}
\item{UP.DR}{minimal detection rate of a gene for segmentation.}
\item{win.size}{minimal window size for segmentation.}
\item{norm.cell.names}{names of known normal cells, or "".}
\item{KS.cut}{segmentation parameter, 0 to 1.}
\item{sam.name}{sample name, used as the prefix of every output file.}
\item{distance}{"euclidean", "pearson" or "spearman".}
\item{test.emd}{ignored: in CopyKAT-R 1.2.5 it only adds a heatmap side bar.}
\item{output.seg}{"TRUE" to write a seg file for IGV.}
\item{plot.genes}{accepted for compatibility; the gene-level heatmap PDF is not drawn.}
\item{genome}{"hg20" or "mm10".}
\item{n.cores}{number of cores. Results do not depend on it.}
}
\value{
A list with \code{prediction} (data frame of \code{cell.names} and \code{copykat.pred}),
\code{CNAmat} (bin coordinates and the final matrix) and \code{hclustering} (an
\code{hclust} object), as CopyKAT-R returns it. In cell-line mode, only
\code{CNAmat} and \code{hclustering}.
}
\details{
This package replaces CopyKAT-R (github.com/navinlabcode/copykat) under the same
name. The computation runs in CopyKAT-Py with its \code{r} profile, which makes the
same decisions as CopyKAT-R run with \code{n.cores = 1}; output files are written
by R with CopyKAT-R's own \code{write.table} calls and file names.

The CopyKAT-R release to match is \code{options(copykat.r_version = "1.1.0")} or
the environment variable \code{COPYKAT_R_VERSION}; the default is "1.2.5". The
Python interpreter is \code{options(copykat.python)}, the environment variable
\code{COPYKAT_PYTHON}, or \code{python3} on the PATH.

The heatmap JPEG is drawn by CopyKAT-Py and looks different from CopyKAT-R's.
}
