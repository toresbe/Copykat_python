\name{copykat_backend}
\alias{copykat_backend}
\title{The Python interpreter that runs CopyKAT-Py}
\description{Finds the Python interpreter used to run CopyKAT-Py.}
\usage{copykat_backend()}
\value{Path of the interpreter: \code{options(copykat.python)}, else the environment variable \code{COPYKAT_PYTHON}, else \code{python3} on the PATH.}
