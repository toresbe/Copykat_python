# Using this package in OpenScPCA in place of CopyKAT-R

[OpenScPCA](https://github.com/AlexsLemonade/OpenScPCA-analysis) modules call
`copykat::copykat()` from CopyKAT-R. `r-package/copykat` in this repository is an
R package with the same name and the same `copykat()` function: same arguments,
same files written to the working directory, same returned list. The computation
runs in this package (CopyKAT-Py) with its `r` profile, which makes the same
decisions as CopyKAT-R. A module switches by changing its lock files and two
lines of its Dockerfile; its R scripts stay as they are.

## Where it lives

The drop-in is kept on its own branch, `openscpca-dropin`, apart from `main`, so
changes to `main` never reach OpenScPCA by surprise. Modules pin an exact commit
of that branch: renv records it as `RemoteSha`, and the pip line names the same
commit. Use the same commit for both, since the R package and the Python package
are versioned together.

## What a module changes

Three changes, shown for `cell-type-ETP-ALL-03`, which runs CopyKAT-R 1.1.0 in its
CI workflow and already has a conda environment with Python 3.11.

**1. `renv.lock`**: point the `copykat` entry at this repository. The easiest way
is to let renv write it:

```r
renv::install("toresbe/Copykat_python/r-package/copykat@openscpca-dropin")
renv::snapshot()
```

which gives an entry like this one (no CopyKAT-R dependencies are needed any more):

```json
"copykat": {
  "Package": "copykat",
  "Version": "1.2.5.9000",
  "Source": "GitHub",
  "RemoteType": "github",
  "RemoteHost": "api.github.com",
  "RemoteUsername": "toresbe",
  "RemoteRepo": "Copykat_python",
  "RemoteSubdir": "r-package/copykat",
  "RemoteRef": "openscpca-dropin",
  "RemoteSha": "<commit>",
  "Requirements": ["Matrix", "R"]
}
```

**2. `environment.yml`**: add the Python package to the module's conda environment,
then regenerate `conda-lock.yml` as usual (`conda-lock --file environment.yml`):

```yaml
  - pip:
      - sam-algorithm==1.0.2
      - "copykat-py @ git+https://github.com/toresbe/Copykat_python@<commit>"
```

**3. `Dockerfile`**: tell the R package which Python to use and which CopyKAT-R
release to match:

```dockerfile
ENV COPYKAT_PYTHON=/opt/conda/envs/${ENV_NAME}/bin/python
ENV COPYKAT_R_VERSION=1.1.0
```

`COPYKAT_R_VERSION` is `1.2.5` by default; set it to the release in the module's
current `renv.lock` (ETP-ALL-03, nonETP-ALL-03 and ewings pin 1.1.0; wilms-tumor-06
pins 1.2.5). The same settings can be made from R with
`options(copykat.python = ..., copykat.r_version = ...)`.

A module without a conda environment can install Python with uv instead:

```dockerfile
COPY --from=ghcr.io/astral-sh/uv:0.9 /uv /usr/local/bin/uv
RUN uv venv --python 3.12 /opt/copykat-py \
  && uv pip install --python /opt/copykat-py/bin/python \
     "copykat-py @ git+https://github.com/toresbe/Copykat_python@<commit>"
ENV COPYKAT_PYTHON=/opt/copykat-py/bin/python
```

## What stays the same

- **Arguments**: CopyKAT-R 1.2.5's full argument list, which includes 1.1.0's.
  `rawmat` can be a dense matrix or any Matrix sparse matrix (CopyKAT-R itself
  needs a dense matrix unless a package such as SeuratObject is loaded).
- **Returned list**: `prediction`, `CNAmat` and `hclustering` (an `hclust`
  object), or `CNAmat` and `hclustering` in cell-line mode, with the same names,
  classes, row names and column order.
- **Files**: the files CopyKAT-R writes, under the names of the release being
  matched. R writes them with CopyKAT-R's own `write.table` calls, so the format is
  the same. For example 1.1.0 writes `{sam.name}_copykat_prediction.txt`,
  `_CNA_results.txt`, `_CNA_raw_results_gene_by_cell.txt`,
  `_clustering_results.rds` and `_heatmap.jpeg`; 1.2.5 renamed most of them
  (`_final_results_bin_by_cell.txt`, `_raw_results_gene_by_cell.txt`,
  `_raw_results_bin_by_cell.txt`, `_bin_by_cell_heatmap.jpeg`, no clustering
  file).
- **Calls**: the same call for every cell as CopyKAT-R run with `n.cores = 1`, and
  the same values to about 1e-10 (see "Evidence" below).

## What differs

- **The heatmap** JPEG is drawn by this package, so it looks different. It has
  the same name and shows the same matrix.
- **`plot.genes = "TRUE"`**: CopyKAT-R also draws a gene-level heatmap PDF
  (`_with_genes_heatmap.pdf` in 1.1.0); that file is not written. No OpenScPCA
  module reads it.
- **`cell.group`, `test.emd`** (1.2.5) only add side bars to CopyKAT-R's heatmap
  and are ignored.
- **`n.cores`** makes it faster but does not change results. CopyKAT-R's results
  do change with `n.cores > 1` (next section).
- **Speed**: on the 302-cell sample bundled with this package, 13 s with four
  cores against CopyKAT-R's 111 s on one; a simulated 2,000-cell sample takes 28 s
  end to end, R's file writing included, where CopyKAT-R needs about 55 minutes on
  one core (`docs/profiles.md`). The gap grows with the number of cells.

## Why "the same calls" means CopyKAT-R with one core

CopyKAT-R calls `set.seed(1234)`, but with `n.cores > 1` its per-cell random draws
in the segmentation step come from randomly seeded worker streams, so two runs
of the same sample give different results. On simulated samples, R with four
cores moved 30 of 300 and 77 of 296 calls compared with R on one core
(`docs/profiles.md`). OpenScPCA modules run CopyKAT-R with 4 to 16 cores or
`detectCores() - 1`, so their current results are one draw among many. This
package reproduces the one-core run, which is the only reproducible one, and
gives the same result with any number of cores.

ETP-ALL-03 and nonETP-ALL-03 wrap each `copykat()` call in `tryCatch` because
"copyKAT can fail stochastically in testing". That randomness is the same
multi-core behaviour; with this package a sample either always succeeds or
always fails.

## Evidence

`verify/dropin/` runs a `copykat()` call the way a module does, once with
CopyKAT-R and once with this R package, and compares what each returned and
wrote:

```bash
R CMD INSTALL -l ~/R-dropin r-package/copykat
verify/make_input.py bundled data/bundled
Rscript verify/dropin/run_copykat_call.R ~/R-copykat-1.1.0 data/bundled runs/R  n.cores=1
COPYKAT_R_VERSION=1.1.0 Rscript verify/dropin/run_copykat_call.R ~/R-dropin data/bundled runs/py n.cores=4
Rscript verify/dropin/compare.R runs/R runs/py
```

Extra `name=value` arguments go to `copykat()`. A dataset folder may hold
`normal_cells.txt` for `norm.cell.names`.

Results (CopyKAT-R from github.com/navinlabcode/copykat, R 4.3.3, x86-64; CopyKAT-R
on one core, this package on four):

| Dataset | Cells | Call as in | Release | Calls differing | Max difference, CNAmat | CopyKAT-R | This package |
|---|---|---|---|---|---|---|---|
| Bundled sample | 302 | defaults | 1.1.0 | 0 | 4.0e-11 | 111 s | 14 s |
| Bundled sample | 302 | defaults | 1.2.5 | 0 | 4.0e-11 | 111 s | 13 s |
| Simulated, 60% tumour, reference | 300 | ETP-ALL-03 | 1.1.0 | 0 | 4.7e-12 | 85 s | 8 s |
| Simulated, 70% tumour, 1/3 depth, reference | 300 | ETP-ALL-03 | 1.1.0 | 0 | 3.1e-11 | 81 s | 9 s |
| Simulated, 20% tumour | 300 | ewings | 1.1.0 | 0 | 1.4e-11 | 89 s | 10 s |
| Simulated, 60% tumour, reference | 300 | wilms-tumor-06, euclidean | 1.2.5 | 0 | 5.5e-11 | 85 s | 13 s |
| Simulated, 70% tumour, 1/3 depth, reference | 300 | wilms-tumor-06, spearman | 1.2.5 | 0 | 5.4e-11 | 73 s | 12 s |
| Simulated, 20% tumour | 300 | wilms-tumor-06, spearman | 1.2.5 | 0 | 5.9e-11 | 89 s | 13 s |

In every run the returned `prediction` data frame is `identical()` to CopyKAT-R's,
the clustering has the same merges and leaf order, and every output file has the
same name and contents to within 1e-10. The one exception is the gene-level PDF
that `plot.genes = "TRUE"` asks CopyKAT-R for (see "What differs"). "Call as in" means the
arguments that module passes: ETP-ALL-03 uses `id.type = "Ensemble"`,
`KS.cut = 0.1`, `plot.genes = "TRUE"` and known normal cells; wilms-tumor-06 uses
`KS.cut = 0.05` with either distance.

The R package's results come from the same code as `copykat-py --profile r`,
which `verify/verify.sh` checks against CopyKAT-R step by step. Those checks also
cover samples with no tumour and with 10% and 90% tumour, and a 2,000-cell sample
(`docs/profiles.md`).

The simulated samples come from the synthetic-truth simulator
(`tests/synthetic/synthetic_data.py` on the `claude/project-thread-60caw9` branch):
negative binomial counts for 8,000 real genes named by Ensembl ID, as in ScPCA
data, with gains of chr7 and chr20 and losses of chr10 and 3p in the tumour
cells. "Reference" means half of the normal cells were passed as
`norm.cell.names`, as ETP-ALL-03 and wilms-tumor-06 do.

## Not covered yet

- **Real ScPCA samples**: these runs use the bundled sample and simulated ones.
  The next step is to run a module's own samples through `verify/dropin/`, for
  example ETP-ALL-03's test data.
- **Cell-line mode and `genome = "mm10"`**: the files and the returned list are
  written as above, but steps 7-8 use this package's own clustering there rather
  than CopyKAT-R's, so calls are not guaranteed to match. No OpenScPCA module uses
  either.
- **CopyKAT-R on arm64** (for example Apple silicon) computes one statistic with
  64-bit rather than 80-bit sums and can, rarely, place a breakpoint differently;
  this package follows x86-64.

## Something we noticed in wilms-tumor-06

`scripts/05_copyKAT.R` moves `{sample}_copykat_heatmap.jpeg` and
`{sample}_copykat_CNA_results.txt` and deletes
`{sample}_copykat_CNA_raw_results_gene_by_cell.txt` and
`{sample}_copykat_clustering_results.rds`. Those are CopyKAT-R 1.1.0's names, but
the module's `renv.lock` pins CopyKAT-R 1.2.5 (`01924c0`), which writes none of
them. We have not run the module, but as written the script should stop at the
first `fs::file_move` with that lock file. It is an exploratory step that CI does
not run, which may be why it has not come up.
