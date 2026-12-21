"""Back end for the R package in ``r-package/copykat``: CopyKAT-R's ``copykat()``, computed here.

The R package writes the count matrix and the arguments to a directory, runs
``python -m copykat_py.r_bridge``, and reads back the results that CopyKAT-R keeps
in memory. It then writes CopyKAT-R's output files with R's own ``write.table``, so
R decides every file name and number format; this module only computes.

Everything runs with the ``r`` profile (the default), so the decisions match
CopyKAT-R run with ``n.cores = 1`` for the release named by ``--r-version``.

Files written to ``--output`` (numbers as little-endian float64, column-major):

==========================  ================================================
``cells.txt``               cells kept by the filters, in R's column order
``prediction.txt``          one call per kept cell, same order (absent in cell-line mode)
``coords.tsv``              leading columns of ``CNAmat`` (bins, or genes for mm10)
``mat_adj.f64``             the final matrix (``mat.adj``)
``gene_anno.tsv``           ``RNA.copycat``'s gene annotation columns
``gene_by_cell.f64``        ``results.com``, genes x cells
``bins.f64``                ``uber.mat.adj``, before the baseline adjustment (hg20)
``hclust_merge.tsv``        ``hcc$merge``, R's convention
``hclust_height.f64``       ``hcc$height``
``hclust_order.txt``        ``hcc$order``
``heatmap.jpeg``            heatmap, drawn by this package
``CNA_results.seg``         with ``--output-seg``
==========================  ================================================
"""

import argparse
import os
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
import numpy.typing as npt
from scipy.io import mmread


def linkage_to_hclust(Z: npt.ArrayLike) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Convert a SciPy linkage matrix to R's ``hclust`` ``merge``, ``height`` and ``order``.

    Follows R's ``hcass2`` conventions: singletons are negative, clusters are the
    (1-based) step that formed them; a singleton is listed before a cluster, two
    singletons and two clusters in increasing order. ``order`` lists the leaves
    left to right, expanding each merge's first member before its second.
    """
    Z = np.asarray(Z, dtype=np.float64)
    n = Z.shape[0] + 1
    merge = np.empty((n - 1, 2), dtype=np.int64)
    for step, (a, b) in enumerate(Z[:, :2].astype(np.int64)):
        pair = []
        for node in (a, b):
            pair.append(-(node + 1) if node < n else node - n + 1)
        x, y = pair
        if (x > 0 and y < 0) or (x < 0 and y < 0 and -x > -y) or (x > 0 and y > 0 and x > y):
            x, y = y, x
        merge[step] = (x, y)

    order: list[int] = []
    stack = [n - 1]  # merge rows, 1-based; leaves pushed as negatives
    while stack:
        node = stack.pop()
        if node < 0:
            order.append(-node)
            continue
        x, y = merge[node - 1]
        stack.append(int(y))
        stack.append(int(x))
    return merge, Z[:, 2].copy(), np.asarray(order, dtype=np.int64)


def _write_f64(path: Path, values: npt.ArrayLike) -> None:
    np.asarray(values, dtype="<f8").ravel(order="F").tofile(path)


def _read_lines(path: Path) -> list[str]:
    with open(path, encoding="utf-8") as handle:
        return [line.rstrip("\n") for line in handle]


def _read_leading_columns(path: Path, n: int) -> str:
    """The first ``n`` tab-separated columns of every line of ``path``, verbatim."""
    with open(path, encoding="utf-8") as handle:
        return "".join("\t".join(line.split("\t", n)[:n]).rstrip("\n") + "\n" for line in handle)


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="python -m copykat_py.r_bridge", description=__doc__.splitlines()[0])
    parser.add_argument("--input", required=True, help="directory with matrix.mtx, genes.txt, barcodes.txt")
    parser.add_argument("--output", required=True, help="directory for the results")
    parser.add_argument("--r-version", default="1.2.5", choices=["1.2.5", "1.1.0"])
    parser.add_argument("--id-type", default="S")
    parser.add_argument("--cell-line", default="no", choices=["yes", "no"])
    parser.add_argument("--ngene-chr", type=int, default=5)
    parser.add_argument("--min-gene-per-cell", type=int, default=200)
    parser.add_argument("--low-dr", type=float, default=0.05)
    parser.add_argument("--up-dr", type=float, default=0.1)
    parser.add_argument("--win-size", type=int, default=25)
    parser.add_argument("--ks-cut", type=float, default=0.1)
    parser.add_argument("--sam-name", default="")
    parser.add_argument("--distance", default="euclidean")
    parser.add_argument("--output-seg", action="store_true")
    parser.add_argument("--no-heatmap", action="store_true", help="skip drawing the heatmap")
    parser.add_argument("--genome", default="hg20", choices=["hg20", "mm10"])
    parser.add_argument("--n-cores", type=int, default=1)
    return parser


def run(args: argparse.Namespace) -> None:
    from copykat_py.copykat import copykat

    in_dir = Path(args.input).resolve()
    out_dir = Path(args.output).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    matrix = mmread(in_dir / "matrix.mtx").tocsc()
    rawmat = {
        "matrix": matrix,
        "genes": np.asarray(_read_lines(in_dir / "genes.txt"), dtype=object),
        "barcodes": np.asarray(_read_lines(in_dir / "barcodes.txt"), dtype=object),
    }
    normal_file = in_dir / "normal_cells.txt"
    normal_cells: str | list[str] = ""
    if normal_file.exists():
        normal_cells = [cell for cell in _read_lines(normal_file) if cell]
        if not normal_cells:
            normal_cells = ""

    work = Path(tempfile.mkdtemp(prefix="work-", dir=out_dir))
    stages = work / "stages"
    old_cwd = os.getcwd()
    os.environ.setdefault("MPLCONFIGDIR", str(work / ".mplconfig"))
    os.chdir(work)
    try:
        result = copykat(
            rawmat=rawmat,
            id_type=args.id_type,
            cell_line=args.cell_line,
            ngene_chr=args.ngene_chr,
            min_gene_per_cell=args.min_gene_per_cell,
            LOW_DR=args.low_dr,
            UP_DR=args.up_dr,
            win_size=args.win_size,
            norm_cell_names=normal_cells,
            KS_cut=args.ks_cut,
            sam_name=args.sam_name,
            distance=args.distance,
            output_seg=args.output_seg,
            plot_genes=not args.no_heatmap,
            genome=args.genome,
            n_cores=args.n_cores,
            profile="r",
            r_version=args.r_version,
            dump_stages=str(stages),
            dump_stages_only={"bins", "gene_by_cell"},
        )
    finally:
        os.chdir(old_cwd)

    prefix = f"{args.sam_name}_copykat_"
    cna = result["CNAmat"]
    Z = result["hclustering"]["Z"]
    n_cells = Z.shape[0] + 1
    n_lead = cna.shape[1] - n_cells
    cells = [str(c) for c in cna.columns[n_lead:]]

    (out_dir / "cells.txt").write_text("".join(f"{c}\n" for c in cells), encoding="utf-8")
    cna.iloc[:, :n_lead].to_csv(out_dir / "coords.tsv", sep="\t", index=False)
    _write_f64(out_dir / "mat_adj.f64", cna.iloc[:, n_lead:].to_numpy(dtype=np.float64))

    if "prediction" in result:
        calls = dict(
            zip(result["prediction"]["cell.names"].astype(str), result["prediction"]["copykat.pred"], strict=True)
        )
        (out_dir / "prediction.txt").write_text("".join(f"{calls[c]}\n" for c in cells), encoding="utf-8")

    # RNA.copycat: the annotation columns as this package wrote them (R reads them
    # with read.delim, as before), and the values exactly, in binary.
    gene_values = np.fromfile(stages / "gene_by_cell" / "values.f64", dtype="<f8")
    gene_file = work / f"{prefix}CNA_raw_results_gene_by_cell.txt"
    with open(gene_file, encoding="utf-8") as handle:
        n_anno = len(handle.readline().rstrip("\n").split("\t")) - n_cells
    anno = _read_leading_columns(gene_file, n_anno)
    (out_dir / "gene_anno.tsv").write_text(anno, encoding="utf-8")
    gene_values.tofile(out_dir / "gene_by_cell.f64")
    del gene_values
    if (stages / "bins").exists():
        shutil.move(stages / "bins" / "values.f64", out_dir / "bins.f64")

    merge, height, order = linkage_to_hclust(Z)
    np.savetxt(out_dir / "hclust_merge.tsv", merge, fmt="%d", delimiter="\t")
    _write_f64(out_dir / "hclust_height.f64", height)
    np.savetxt(out_dir / "hclust_order.txt", order, fmt="%d")

    heatmap = work / f"{prefix}heatmap.png"
    if heatmap.exists():
        from PIL import Image

        with Image.open(heatmap) as image:
            image.convert("RGB").save(out_dir / "heatmap.jpeg", quality=90)
    seg = work / f"{prefix}CNA_results.seg"
    if seg.exists():
        shutil.move(seg, out_dir / "CNA_results.seg")
    log = work / "copykat_run.log"
    if log.exists():
        shutil.move(log, out_dir / "copykat_run.log")
    shutil.rmtree(work, ignore_errors=True)


def main(argv: list[str] | None = None) -> int:
    run(_build_parser().parse_args(argv))
    return 0


if __name__ == "__main__":
    sys.exit(main())
